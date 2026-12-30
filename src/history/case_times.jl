"""
    CaseTimeSweep(; condition_on_network=false)

Visit every free date of a complete one-pass [`CaseReports`](@ref) roster
once in shuffled order. Propose uniformly inside the current report,
latency and stage bounds, with a Metropolis decision at each date.
By default integrate over every possible parent, including for infections
whose possible sources change as a date moves. With
`condition_on_network=true`, restrict dates to preserve the current
network (a temporary draw for ILM). Redraw all retained links at the end.

Requires separate, local, time-independent source rates, hard bounds
alone, distinct dates and no network prior. Under first-event conditioning
everyone must start susceptible and finish removed. Exact durations need
[`ShiftEventTime`](@ref) instead. The dense pair table costs 8n² bytes.
"""
struct CaseTimeSweep
  condition_on_network::Bool
end
CaseTimeSweep(;condition_on_network=false) = CaseTimeSweep(condition_on_network)
_move_kind(::CaseTimeSweep,problem) = :mh
_move_name(m::CaseTimeSweep) = m.condition_on_network ?
  "CaseTimeSweep(conditional on sources)" : "CaseTimeSweep(marginal)"

function _case_exclusion(problem)
  m = problem.model
  records = problem.case_reports
  _has_case_roster(problem) && records !== nothing ||
    return "A case sweep requires complete CaseReports."
  m isa EpidemicModel{PhyloILM} && return "Sequence evidence depends on both dates and parents."
  m.tnprior === nothing || return "A network prior changes the source probabilities."
  _decomposed(m) || return "A case sweep requires separate source rates."
  isempty(m.changes) && _has_local_rates(m) || return "A case sweep needs local, constant rates."
  problem.law === nothing || return "A case sweep only supports hard report bounds."
  any(d -> d.lower == d.upper, _durations(problem.constraints)) &&
    return "An exact duration needs a joint date update."
  problem.evidence.fixed_paths === nothing || return "Use general date moves with fixed paths."
  pinned = [w.lower for w in problem.constraints.windows if w.lower == w.upper]
  allunique(pinned) || return "Use general date moves for simultaneous events."
  if m.conditioning === :first_event
    roles = _one_pass_edges(m.graph)
    all(==(roles.acquisition.from),m.initial) && records.removals !== nothing &&
      all(t -> t isa Real,records.removals) ||
      return "A first-event case sweep needs susceptible entry and removal of every case."
  end
  return nothing
end

_prefer_case_sweep(problem) =
  _case_exclusion(problem) === nothing && _sir_table_bytes(problem) <= 64 * 1024^2 &&
  !_can_use_sir(problem) && any(w -> w.lower < w.upper,problem.constraints.windows)

# The course can be censored on either side. A date of -Inf means that
# the transition has already happened at entry, Inf that it never happens.
# SI and SIR share the same vector for acquisition and infectious onset.
struct _CaseDates
  acquired::Vector{Float64}
  onset::Vector{Float64}
  removed::Vector{Float64}
end

function _case_dates(h,roles)
  a = [s === roles.acquisition.from ? Inf : -Inf for s in h.initial]
  o = roles.acquisition === roles.onset ? a :
      [s === roles.onset.from || s === roles.acquisition.from ? Inf : -Inf for s in h.initial]
  r = [roles.removal !== nothing && s === roles.removal.to ? -Inf : Inf for s in h.initial]
  dates = _CaseDates(a,o,r)
  for e in h
    _case_vector(dates,roles,e)[e.individual] = e.time
  end
  return dates
end

_case_vector(d,roles,e) = e.transition === roles.acquisition.name ? d.acquired :
                          e.transition === roles.onset.name ? d.onset : d.removed

# A right-censored onset never contributes to a pair. Keep roster order
# when filtering a dense model and respect any more specific support.
_case_sources(d) = all(t -> t < Inf,d.onset) ? eachindex(d.onset) : findall(t -> t < Inf,d.onset)
function _case_candidates(r,i,states,sources)
  r.candidates === nothing && _sparse_pairs(r.pair) === nothing && return sources
  return _candidates(r,i,states)
end

_case_rates(m,p,d,roles,pair=zeros(length(m.initial),length(m.initial));bounds=nothing) =
  _case_rates(m,p,d,roles,pair,getproperty(m.rates,roles.acquisition.name),bounds)
function _case_rates(m,p,d,roles,pair,rates::SourceRates,bounds)
  n = length(m.initial)
  pop = m.population
  # Only the two endpoints can be read by a local pair rate.
  states = fill(roles.onset.to,n)
  outside, progression, recovery = zeros(n), zeros(n), zeros(n)
  # Roster membership is fixed, but every rate may depend on parameters.
  fill!(pair,0.)
  sources = _case_sources(d)
  for i in 1:n
    d.acquired[i] == -Inf && continue
    states[i] = roles.acquisition.from
    outside[i] = _individual_rate(rates.external,p,pop,i,states,1)
    latest = bounds === nothing || d.acquired[i] == Inf ? Inf : bounds.latest[i]
    for j in _case_candidates(rates,i,states,sources)
      (j == i || d.onset[j] == Inf || d.removed[j] == -Inf) && continue
      # A date can move anywhere inside its window during the pass.
      # Skip a pair only when even the widest allowed overlap is empty.
      if bounds !== nothing && d.onset[j] != -Inf && bounds.earliest[j] >= latest
        continue
      end
      pair[j,i] = _pair_rate(rates.pair,p,pop,i,j,states,1)
    end
    states[i] = roles.onset.to
  end
  if roles.acquisition !== roles.onset
    fill!(states,roles.onset.from)
    rate = getproperty(m.rates,roles.onset.name)
    for i in 1:n
      d.acquired[i] < Inf && d.onset[i] > -Inf &&
        (progression[i] = _individual_rate(rate,p,pop,i,states,1))
    end
  end
  if roles.removal !== nothing
    fill!(states,roles.removal.from)
    rate = getproperty(m.rates,roles.removal.name)
    for i in 1:n
      d.onset[i] < Inf && d.removed[i] > -Inf &&
        (recovery[i] = _individual_rate(rate,p,pop,i,states,1))
    end
  end
  return (;outside,progression,recovery,pair,first_event=m.conditioning === :first_event)
end

# Endpoint states and membership are fixed throughout this pass. Give
# ordinary replay and parent sampling the same table used by the date
# ratios, without evaluating every spatial callback a second time.
function _case_model(m,roles,table)
  names = keys(m.rates)
  rates = map(names) do name
    if name === roles.acquisition.name
      r = getproperty(m.rates,name)
      SourceRates(table.outside,table.pair;r.candidates)
    elseif name === roles.onset.name
      table.progression
    else
      table.recovery
    end
  end
  return _model_with(m;rates=NamedTuple{names}(rates))
end

# Only a child's acquisition and the start and end of its parent's
# infectious period constrain a link. Read the current dates each time.
_case_families(n) = (;parents=zeros(Int,n),children=[Int[] for _ in 1:n])

function _case_links(rng,m,draw,families=_case_families(length(m.initial)))
  links = draw.sources === nothing ? sample_sources(rng,m,draw.history,draw.parameters) : draw.sources
  parents = fill!(families.parents,0)
  children = families.children
  foreach(empty!,children)
  for link in links
    link.source === nothing && continue
    child, parent = link.child.individual,link.source.individual
    parents[child] = parent
    push!(children[parent],child)
  end
  return (;parents,children)
end

function _case_bounds(d,links,i,acquire,onset,lower,upper,latency)
  if acquire && !onset
    lower = max(lower,d.onset[i]-last(latency))
    upper = min(upper,d.onset[i]-first(latency))
  elseif onset && !acquire && isfinite(d.acquired[i])
    lower = max(lower,d.acquired[i]+first(latency))
    upper = min(upper,d.acquired[i]+last(latency))
  end
  onset && (upper = min(upper,d.removed[i]))
  !acquire && !onset && (lower = max(lower,d.onset[i]))
  if links !== nothing
    parent = links.parents[i]
    if acquire && parent != 0
      lower = max(lower,d.onset[parent])
      upper = min(upper,d.removed[parent])
    end
    if !acquire || onset
      for j in links.children[i]
        if onset
          upper = min(upper,d.acquired[j])
        else
          lower = max(lower,d.acquired[j])
        end
      end
    end
  end
  return lower,upper
end

# The survival integral for j -> i is the pair rate times the overlap
# of j's infectious interval with i's susceptible interval. Only one
# row and/or column changes. First-event conditioning omits the wait
# to the earliest acquisition. The final removed state has no exits.
function _case_survival(d,rates,i,acquire,onset,old,new)
  lo,hi = minmax(old,new)
  delta = new-old
  value = 0.0
  if acquire
    # Waiting for the first event is absent from a conditioned target.
    # Split that interval off before multiplying. Subtracting two totals
    # afterwards can lose all the other rates beside one dominant spark.
    if rates.first_event && lo <= minimum(d.acquired)
      other_time,other_rate = Inf,_RateSum()
      for j in eachindex(d.acquired)
        i == j && continue
        other_time = min(other_time,d.acquired[j])
        other_rate = _add_rate(other_rate,rates.outside[j])
      end
      boundary = clamp(other_time,lo,hi)
      value += delta*rates.progression[i] + sign(delta)*(
        (boundary-lo)*_value(other_rate) - (hi-boundary)*rates.outside[i])
    else
      value += delta*(rates.progression[i]-rates.outside[i])
    end
    incoming = 0.0
    @inbounds @simd for j in eachindex(d.onset)
      width = clamp(d.removed[j],lo,hi)-clamp(d.onset[j],lo,hi)
      incoming += rates.pair[j,i]*width
    end
    value -= copysign(incoming,delta)
  end
  if onset || !acquire
    outgoing = 0.0
    @inbounds @simd for j in eachindex(d.acquired)
      width = clamp(d.acquired[j],lo,hi)-lo
      outgoing += rates.pair[i,j]*width
    end
    change = copysign(outgoing,delta) + rates.recovery[i]*delta
    value += onset ? change - rates.progression[i]*delta : -change
  end
  return value
end

# For a marginal pass, cache the total acquisition hazards. A proposal
# changes the focal jump and any acquisitions crossed by an onset or
# removal. Re-sum after a dominant source leaves to preserve small rates.
function _case_hazard(d,rates,i,time;skip=0)
  total = _RateSum(rates.outside[i],0.0)
  @inbounds for j in eachindex(d.onset)
    if j != skip && d.onset[j] < time <= d.removed[j]
      total = _add_rate(total,rates.pair[j,i])
    end
  end
  return _value(total)
end

function _case_jumps!(pending,hazards,peaks,d,rates,i,acquire,onset,old,new)
  empty!(pending)
  value = 0.0
  if acquire
    hazard = _case_hazard(d,rates,i,new)
    hazard > 0 || return -Inf
    value += log(hazard) - log(hazards[i])
    push!(pending,(i,hazard,hazard))
  end
  if onset || !acquire
    lo,hi = minmax(old,new)
    add = onset == (new < old)
    @inbounds for j in eachindex(d.acquired)
      lo < d.acquired[j] <= hi || continue
      rate = rates.pair[i,j]
      iszero(rate) && continue
      before = hazards[j]
      after = add ? before+rate : before-rate
      # Compare to the peak since the last fresh sum. Several moderate
      # departures can otherwise leave a spurious positive hazard.
      peak = max(peaks[j],after)
      if !add && after <= peak/64
        after = _case_hazard(d,rates,j,d.acquired[j];skip=i)
        peak = after
      end
      after > 0 || return -Inf
      value += log(after)-log(before)
      push!(pending,(j,after,peak))
    end
  end
  return value
end

# All coefficient rows and proposals within a rate move use the same
# dates and acquisition positions. Leave simultaneous events to the
# ordinary event table, which knows the requested within-time order.
function _case_intervals(h,roles,dates=_case_dates(h,roles))
  positions = zeros(Int,individuals(h))
  for (k,e) in enumerate(h)
    k > 1 && h.events[k-1].time == e.time && return nothing
    e.transition === roles.acquisition.name && (positions[e.individual] = k)
  end
  return (;dates,positions,sources=_case_sources(dates))
end

# A recipient and a potential source share at most one interval at risk.
# Evaluate a local pair rate once on that interval. The same rate enters
# the jump hazard if the source is still infectious at acquisition.
function _case_pressure!(d,b,m,h,p,roles,path,r::SourceRates)
  (;dates,positions) = path
  start,stop = _risk_interval(m,h)
  states = fill(roles.onset.to,individuals(h))
  exposure = _RateSum()
  for i in eachindex(states)
    t = dates.acquired[i]
    until = min(t,stop)
    until > start || continue
    states[i] = roles.acquisition.from
    hazard = _RateSum()
    for j in _case_candidates(r,i,states,path.sources)
      j == i && continue
      onset = dates.onset[j]
      onset < until || continue
      left = onset > start ? onset : start
      right = until
      if roles.removal !== nothing
        removed = dates.removed[j]
        right = removed < until ? removed : until
        right > left || continue
      end
      rate = _pair_rate(r.pair,p,m.population,i,j,states,1)
      exposure = _add_rate(exposure,rate*(right-left))
      t == right && (hazard = _add_rate(hazard,rate))
    end
    states[i] = roles.onset.to
    isfinite(t) && (d.hazard[b,positions[i]] += _value(hazard))
  end
  # At conditioned entry the roster is entirely susceptible, so the
  # initial total has no pair component.
  d.exposure[b] += _value(exposure)
  d.backends[b] = :intervals
end

function _case_statistics!(d,b,m,h,p,roles,path)
  individual(r) = r isa SourceRates ? r.external : r
  # A pooled product already has a linear-time event calculation.
  # Expanding its pairs would cost quadratic time on a dense roster.
  source = getproperty(m.rates,roles.acquisition.name)
  if _poolable(source,roles.acquisition,m.graph,length(m.initial)) ||
     !all(r -> _static_coefficient(individual(r)),values(m.rates))
    return _record_rates!(d,b,m,h,p)
  end
  d.backends[b] = :durations
  for (edge,r) in zip(m.graph.transitions,values(m.rates))
    _durations!(d,b,m,h,edge,individual(r))
    r isa SourceRates && _case_pressure!(d,b,m,h,p,roles,path,r)
  end
end

# Recompute the marginal score from the final dates. Neither a sequence
# likelihood nor an observation density is present on a case sweep.
function _case_score(problem,m,h,p,roles,dates)
  _allowed_path(problem,h) || return nothing
  path = _case_intervals(h,roles,dates)
  path === nothing && return nothing
  d = _RateStatistics(1,length(h))
  _case_statistics!(d,1,m,h,p,roles,path)
  return _linear_score(problem,h,p,d,(1.,))
end

# Only one evaluation is needed for a completed date or allocation pass.
# Apply the linear multipliers in place of compiling a reusable polynomial.
function _linear_total(row,scale)
  total = _RateSum()
  for i in eachindex(row)
    total = _add_rate(total,_positive_product(row[i],scale[i]))
  end
  return _value(total)
end

function _linear_score(problem,h,p,d,scale)
  value = -_linear_total(d.exposure,scale)
  for k in axes(d.hazard,2)
    rate = _linear_total(view(d.hazard,:,k),scale)
    rate > 0 || return nothing
    if k == 1 && problem.model.conditioning === :first_event
      value += _first_jump(rate,_linear_total(d.first,scale))
    else
      value += log(rate)
    end
  end
  prior = _parameter_prior(problem.model,p,problem.priors)
  score = HistoryScore(value,0.,0.,prior,0.)
  return _supported(problem,h,p,score) ? score : nothing
end

function _case_setup(problem)
  reason = _case_exclusion(problem)
  reason === nothing || throw(ArgumentError(reason))
  n = length(problem.model.initial)
  limits = Dict((w.individual,w.transition) => (w.lower,w.upper) for w in problem.constraints.windows)
  latency = something(problem.case_reports.latency,(0.0,Inf))
  roles = _one_pass_edges(problem.model.graph)
  earliest = [first(get(limits,(i,roles.onset.name),(-Inf,Inf))) for i in 1:n]
  latest = [last(get(limits,(i,roles.acquisition.name),(-Inf,Inf))) for i in 1:n]
  # Each prepared move belongs to one chain. The History constructor
  # copies its input events, so these buffers never alias retained draws.
  scratch = (;events=Event[],order=Int[],times=Set{Float64}(),families=_case_families(n),
              pending=Tuple{Int,Float64,Float64}[])
  return (;roles,limits,latency,pair=zeros(n,n),bounds=(;earliest,latest),scratch)
end

function _prepare_move(mc,problem,move::CaseTimeSweep,index)
  label = string(index," ",_move_name(move))
  stats = get!(() -> _MoveStats(:mh),mc.stats,label)
  return (move=move,stats=stats,block=nothing,setup=_case_setup(problem))
end

function _sweep_dates(rng,move,problem,draw,stats,setup)
  started = time_ns()
  m,h,p = problem.model,draw.history,draw.parameters
  (;roles,limits,latency,scratch) = setup
  dates = _case_dates(h,roles)
  rates = _case_rates(m,p,dates,roles,setup.pair;bounds=setup.bounds)
  fixed = _case_model(m,roles,rates)
  links = move.condition_on_network ? _case_links(rng,fixed,draw,scratch.families) : nothing
  hazards = links === nothing ? [isfinite(t) ? _case_hazard(dates,rates,i,t) : 0.0
                                for (i,t) in enumerate(dates.acquired)] : nothing
  peaks = hazards === nothing ? nothing : copy(hazards)
  pending = empty!(scratch.pending)
  # One deletion and insertion per accepted date otherwise repeatedly
  # grows the hash table as the pass proceeds.
  times = sizehint!(empty!(scratch.times),2length(h))
  for e in h
    push!(times,e.time)
  end
  length(times) == length(h) || throw(ArgumentError("A case sweep needs distinct dates."))
  events = copyto!(resize!(scratch.events,length(h)),h.events)
  order = copyto!(resize!(scratch.order,length(h)),eachindex(events))
  for k in shuffle!(rng,order)
    e = events[k]
    i,old = e.individual,e.time
    lo,hi = limits[i,e.transition]
    lo < hi || continue
    acquire = e.transition === roles.acquisition.name
    onset = e.transition === roles.onset.name
    lo,hi = _case_bounds(dates,links,i,acquire,onset,lo,hi,latency)
    new = lo + rand(rng)*(hi-lo)
    outcome = :infeasible
    if lo < new < hi && !(new in times)
      ratio = _case_survival(dates,rates,i,acquire,onset,old,new)
      if links === nothing
        ratio += _case_jumps!(pending,hazards,peaks,dates,rates,i,acquire,onset,old,new)
      end
      if log(rand(rng)) < ratio
        _case_vector(dates,roles,e)[i] = new
        events[k] = Event(new,e)
        delete!(times,old)
        push!(times,new)
        for (j,hazard,peak) in pending
          hazards[j],peaks[j] = hazard,peak
        end
        outcome = :accepted
      else
        outcome = :rejected
      end
    end
    if stats !== nothing
      stats.attempted_dates === nothing && (stats.attempted_dates = Set{Int}())
      push!(stats.attempted_dates,e.id)
      _count_move!(stats,outcome,outcome === :accepted,started)
      started = time_ns()
    end
  end
  return _with_events(h,events),fixed,dates,started
end

function _case_sweep(rng,move,problem,draw,work,stats,setup)
  next,fixed,dates,started = _sweep_dates(rng,move,problem,draw,stats,setup)
  p = draw.parameters
  score = _case_score(problem,fixed,next,p,setup.roles,dates)
  score === nothing && error("A case sweep produced a history outside support")
  result = _restore_sources(rng,fixed,next,p,score)
  stats === nothing || (stats.nanoseconds += time_ns()-started)
  return _accepted(work,result)
end

apply_move(rng,move::CaseTimeSweep,problem,draw,work) =
  _case_sweep(rng,move,problem,draw,work,nothing,_case_setup(problem))
_apply_step(rng,move::CaseTimeSweep,step,problem,old,work,interval) =
  _case_sweep(rng,move,problem,old,work,step.stats,step.setup)
