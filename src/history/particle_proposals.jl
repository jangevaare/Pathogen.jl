# The initial importance law is part of the algorithm. Starting points
# selected for MCMC, including high-scoring or guided starts, are not
# draws from that law. Only the observed paths and marks can be reused.
function _particle_template(fit::MCMC{DiseaseGraph}, history)
  problem = fit.problem
  m = problem.model
  required = m.conditioning === :legacy || length(problem.hidden) != length(m.initial)
  if history === nothing && required && !isempty(fit.markov_chains)
    history = first(fit.markov_chains).current.history
  end
  if history === nothing
    required && throw(ArgumentError("Supply the fixed paths or legacy event roster with history"))
  else
    _check_history(m, history)
    _same_fixed_paths(fit,history) ||
      throw(ArgumentError("The fixed paths or legacy events differ from those in fit"))
  end
  return history
end

function _particle_template(fit::MCMC{S}, history) where S<:DiseaseStateSequence
  history === nothing || throw(ArgumentError("One-pass dates are proposed from the reports"))
  ext = fit.event_extents
  for b in (ext.infection, ext.exposure, ext.removal)
    b === nothing && continue
    0 <= first(b) <= last(b) < Inf ||
      throw(ArgumentError("Use finite nonnegative delay bounds for a one-pass particle fit"))
  end
  return nothing
end

# A continuous interval supplies one density factor. A pinned date
# has probability one in the proposal and no width in the integral.
function _date_logdensity(bounds)
  a,b = bounds
  a <= b && isfinite(b-a) || throw(ArgumentError("Incompatible or unbounded date window"))
  return a == b ? 0.0 : -log(b-a)
end

function _particle_time(rng, bounds)
  a,b = bounds
  return a == b ? a : rand(rng,Uniform(a,b))
end

# Under first-jump conditioning the marks (including the person's
# episode order) are data. Each proposed date belongs to a specific
# occurrence. Reject an inversion before sorting the population.
function _legacy_dates(rng, problem, reference)
  logq = 0.0
  events = Event[]
  for i in eachindex(reference.initial)
    hidden = i in problem.hidden
    previous = first(reference.window)
    for e in events_for(reference,i)
      proposed = e
      if hidden
        bounds = _event_time_bounds(problem, reference, e)
        logq += _date_logdensity(bounds)
        proposed = Event(e.id, i, e.transition, _particle_time(rng,bounds))
      end
      hidden && proposed.time <= previous && return nothing
      push!(events, proposed)
      previous = proposed.time
    end
  end
  # Legacy columns can record simultaneous jumps in the fixed roster.
  if reference.ties !== :course
    sort!(events,by=e -> e.time)
    any(k -> events[k].time == events[k-1].time, 2:length(events)) && return nothing
  end
  return (history=_with_events(reference,events), logdensity=logq)
end

# Reuse the one-pass date generator. Onset delay, latency and removal
# delay are uniform in the proposal only. The removal bound uses the
# reported onset. A zero latency ties two dates to one coordinate.
function _reported_dates(rng, fit::MCMC{S}) where S
  ext, obs = fit.event_extents, fit.event_observations
  events = generate(rng,Events,fit)
  logq = 0.0
  for i in eachindex(obs.infection)
    if isfinite(events.infection[i])
      logq += _date_logdensity(_onset_bounds(i,ext,obs))
      if State_E in S && isfinite(events.exposure[i])
        logq += _date_logdensity(_bounds(i,State_E,ext,obs,events))
      end
    end
    if State_R in S && isfinite(events.removal[i])
      logq += _date_logdensity(_removal_report_bounds(i,ext,obs))
    end
  end
  return (history=events, logdensity=logq)
end

# The proposal draws constrained jump times first. Keep other exits of
# the same person available. Once the next occurrence of a mark is
# reserved, its rate is absent from the proposal until that date.
mutable struct _ScheduledPaths
  hidden::BitVector
  required::Dict{Tuple{Int,Symbol,Int},Int}
  counts::Dict{Tuple{Int,Symbol},Int}
  logdensity::Union{Float64,_ExactRate}
end

# A simulated waiting time has the same cost in the proposal and in
# replay. For large costs widen the rates and dates before multiplying,
# including when a fixed neighbour has an exit the proposal omits.
function _free_survival(logq, work, m, p, period, total, start, stop)
  if logq isa Float64
    value = logq - total * (stop-start)
    !_wide_replay(value) && isfinite(value) && return value
  end
  rate = _listed_exit_sum(work, m, p, period, _ExactRate)
  return _ExactRate(logq) - rate * (_ExactRate(stop) - _ExactRate(start))
end

function _scheduled_jump!(guide, m, states, e)
  i, name = e.individual, e.transition
  states[i] === transition(m.graph,name).from || return false
  guide.hidden[i] || return true
  key = (i,name)
  count = get(guide.counts,key,0) + 1
  get(guide.required,(i,name,count),0) == e.id || return false
  guide.counts[key] = count
  return true
end

function _free_arrival(rng, guide, work, m, p, time, boundary, period, id)
  _rates!(work,m,p,period)
  k = 0
  total = 0.0
  for j in eachindex(work.rates)
    i, edge = work.person[j], work.edge[j]
    guide.hidden[i] || continue
    name = m.graph.transitions[edge].name
    count = get(guide.counts,(i,name),0) + 1
    haskey(guide.required,(i,name,count)) && continue
    k += 1
    work.person[k], work.edge[k], work.rates[k] = i, edge, work.rates[j]
    total += work.rates[k]
  end
  resize!(work.rates,k)
  jump = total > 0 ? time + randexp(rng)/total : Inf
  guide.logdensity = _free_survival(guide.logdensity,work,m,p,period,total,time,min(jump,boundary))
  jump < boundary || return nothing
  slot = _next_exit(rng,work,total)
  i, name = work.person[slot], m.graph.transitions[work.edge[slot]].name
  F = typeof(guide.logdensity)
  guide.logdensity += F(log(F(work.rates[slot])))
  key = (i,name)
  guide.counts[key] = get(guide.counts,key,0) + 1
  return Event(id,i,name,jump), nothing
end

function _partial_dates(rng, work, problem, p, reference)
  m = problem.model
  hidden = falses(length(m.initial))
  hidden[problem.hidden] .= true
  events = reference === nothing ? Event[] : [e for e in reference if !hidden[e.individual]]
  reserved = Set(e.id for e in events)
  required = Dict{Tuple{Int,Symbol,Int},Int}()
  logq, id = 0.0, 1
  for w in problem.constraints
    hidden[w.individual] || continue
    while id in reserved
      id += 1
    end
    bounds = (w.lower,w.upper)
    logq += _date_logdensity(bounds)
    required[(w.individual,w.transition,w.occurrence)] = id
    push!(events,Event(id,w.individual,w.transition,_particle_time(rng,bounds)))
    id += 1
  end
  sort!(events,by=e -> e.time)
  any(k -> events[k].time == events[k-1].time, 2:length(events)) && return nothing
  !isempty(events) && first(events).time <= m.window[1] && return nothing
  guide = _ScheduledPaths(hidden,required,Dict{Tuple{Int,Symbol},Int}(),logq)
  _reset!(work,m)
  output = _run_process!(rng,Event[],work,nothing,m,p,m.window[1],m.window[2],problem.nmax;
                         fixed=events,fitting=true,guide=guide)
  output === nothing && return nothing
  return (history=History(m.graph,m.initial,m.window,output), logdensity=guide.logdensity)
end

function _particle_dates(rng, fit::MCMC{DiseaseGraph}, p, reference, proposal, work)
  problem = fit.problem
  m = problem.model
  if proposal !== nothing
    draw = proposal(rng,problem,p,reference)
    draw === nothing && return nothing
    isfinite(draw.logdensity) || throw(ArgumentError("Supply the finite log density of each proposed path"))
    _check_history(m,draw.history)
    if reference !== nothing && !_matches_template(problem,reference,draw.history)
      throw(ArgumentError("The proposal changed fixed paths or legacy marks"))
    end
    q = draw.logdensity
    return (history=copy(draw.history),logdensity=_wide_replay(q) ? _ExactRate(q) : Float64(q))
  elseif isempty(problem.hidden)
    return (history=copy(reference),logdensity=0.0)
  elseif m.conditioning === :legacy
    return _legacy_dates(rng,problem,reference)
  elseif isempty(problem.constraints) && length(problem.hidden) == length(m.initial)
    # The entire process was generated forwards. Its exact contribution
    # cancels the corresponding part of replay, including final survival.
    h = _propagate(rng,work,m,p,problem.nmax;fitting=true)
    return h === nothing ? nothing : (history=h,logdensity=nothing)
  end
  return _partial_dates(rng,work,problem,p,reference)
end

_particle_dates(rng, fit::MCMC{S}, p, reference, ::Nothing, work) where S<:DiseaseStateSequence =
  _reported_dates(rng,fit)

_particle_parameters(rng, fit::MCMC{DiseaseGraph}) =
  _start_parameters(rng,fit.problem,nothing,true)
function _particle_parameters(rng, fit::MCMC{S}) where S<:DiseaseStateSequence
  risk = generate(rng,RiskParameters,fit)
  sm = _prior_substitution(rng,fit)
  return sm === nothing ? nothing : (risk=risk,substitution=sm)
end

# Draw independently for each acquisition before adding sequences.
# Mixing in a uniform component can expose rare parents. Use the
# probability under the entire mixture, regardless of which parent wins.
function _particle_origins(rng,m,h,p,mix)
  if iszero(mix)
    result = _try_draw_sources(rng,m,h,p)
    return result === nothing ? nothing : (result.links,result.term)
  end
  links, logq = Transmission[], 0.0
  ok = _each_source(m,h,p) do child, logs
    for k in eachindex(logs)
      source, value = logs[k]
      logs[k] = source => _mixed_origin(value,length(logs),mix)
    end
    origin, lp = _draw_origin(rng,logs)
    push!(links,Transmission(child,origin))
    logq += lp
    return true
  end
  return ok ? (links,logq) : nothing
end

# Before sequences enter, assignments with a zero sequence likelihood
# are still impossible. Integrate this support indicator and draw a
# compatible assignment rather than losing an otherwise valid history.
function _initial_block(rng, model, draw, t, mix)
  adjustment = _source_logmass(t,0.)
  if mix > 0
    # Remove the block's original source/proposal ratio. The sampled
    # parents in this block are discarded. The remaining ones stay fixed.
    links = draw.sources
    for j in eachindex(t.positions)
      logs = t.options[j]
      current = links[t.positions[j]].source
      value = last(logs[findfirst(pair -> first(pair) == current, logs)])
      adjustment += _mixed_origin(value,length(logs),mix) - value
    end
  end
  updated = _draw_assignment(rng,t,draw,model,0.)
  return updated, adjustment
end

function _initial_particle(rng, fit, reference, proposal, mix, work, block=nothing)
  p = _particle_parameters(rng,fit)
  p === nothing && return nothing
  dates = _particle_dates(rng,fit,p,reference,proposal,work)
  dates === nothing && return nothing
  path = dates.history
  h = path isa Events ? History(path) : path
  m = _draw_model(fit,h,p)
  origins = _particle_origins(rng,m,h,p,mix)
  origins === nothing && return nothing
  links, logq = origins
  z = path isa Events ? TransmissionNetwork(h,links) : links
  score = replay(fit,HistoryDraw(path,p,z,HistoryScore(0,0,0,0,0)); workspace=work)
  state = HistoryDraw(path,p,z,score)
  correction = score.source - logq
  table = nothing
  if block !== nothing && all(isfinite,(score.epidemic,score.prior,score.observation,score.source))
    # The original parents were drawn independently after the dates
    # and parameters. Discard both, even if they could explain the data.
    table = _source_table(block,m,state; rng=rng, initial=true)
    if table !== nothing
      table.peak == -Inf && return nothing
      state, adjustment = _initial_block(rng,m,state,table,mix)
      correction += adjustment
      score = state.score
    end
  end
  logtarget(GeneticTarget(0),score) == -Inf && return nothing
  isfinite(sum(score)) || throw(ArgumentError("A particle has an undefined score"))
  # Parameters came from the prior. Genetic evidence enters later.
  q = dates.logdensity
  if q isa _ExactRate || (q !== nothing && (_wide_replay(score.epidemic) || _wide_replay(q))) ||
     _wide_replay(score.observation)
    # A common survival term can be so large that adding the observation
    # likelihood to it rounds away every difference between particles.
    buffer = work === nothing ? LikelihoodWorkspace(m) : work
    epidemic = q === nothing ? zero(_ExactRate) :
      _path_logdensity!(buffer,m,h,p;accumulator=_ExactRate) - _ExactRate(q)
    logw = epidemic + _ExactRate(score.observation) + _ExactRate(correction)
  else
    epidemic = q === nothing ? 0.0 : score.epidemic - q
    logw = epidemic + score.observation + correction
  end
  isfinite(logw) || throw(ArgumentError("A particle has an undefined importance weight"))
  return state, logw, table !== nothing && table.candidates === nothing,
         table !== nothing && table.candidates !== nothing
end

function _initial_particles(rng, fit, reference, proposal, mix, n, block)
  work = fit isa MCMC{DiseaseGraph} ? LikelihoodWorkspace(fit.problem.model) : nothing
  particles, summed, pooled = nothing, 0, 0
  logweights, ancestors = Union{Float64,_ExactRate}[], Int[]
  for i in 1:n
    first_draw = _initial_particle(rng,fit,reference,proposal,mix,work,block)
    first_draw === nothing && continue
    state, logw, exact, sampled = first_draw
    summed += exact
    pooled += sampled
    particles === nothing && (particles = typeof(state)[])
    push!(particles,state)
    push!(logweights,logw)
    push!(ancestors,i)
  end
  particles === nothing && throw(ArgumentError(
    "None of the $n initial particles had support. Check date bounds, missing paths, parents and sample associations or change the proposal."))
  if any(x -> x isa _ExactRate,logweights)
    # Center first, then convert relative log weights to machine precision.
    offset = maximum(_ExactRate,logweights)
    relative = [Float64(_ExactRate(w)-offset) for w in logweights]
    return particles, relative, ancestors, Float64(offset), summed, pooled
  end
  return particles, collect(Float64,logweights), ancestors, 0.0, summed, pooled
end
