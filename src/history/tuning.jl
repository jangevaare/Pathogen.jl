# Store the quantities being compared, never a pilot's complete draw
# history. All estimator alternatives see exactly the same trajectory.
mutable struct _PilotTrace{F}
  fit::F
  questions::Vector{InferenceQuestion}
  methods::Vector{Symbol}
  values::Array{Union{Missing,Float64},3}
  cost::Vector{UInt64}
end

function _pilot_trace(fit,plan,methods,n)
  data = Array{Union{Missing,Float64}}(undef,n,length(fit.markov_chains),length(methods))
  return _PilotTrace(fit,plan.questions,methods,data,zeros(UInt64,length(methods)))
end

function _pilot_monitor(traces,c)
  i = 0
  readers = [_answer_reader(t.fit,t.questions,t.methods;
              skip=t === first(traces) ? nothing : first(traces).methods) for t in traces]
  return function (draw)
    i += 1
    for (read,trace) in zip(readers,traces)
      trace.values[i,c,:] = read(draw,trace.cost)
    end
  end
end

_reset_pilot!(tuning::_ParameterBlocks) = empty!(tuning)

function _reset_pilot!(tuning::_CourseTuning)
  tuning.Σrp = OnlineStats.CovMatrix()
  if tuning.Σsm !== nothing
    tuning.Σsm = OnlineStats.CovMatrix()
  end
  tuning.adapted_Σrp = tuning.adapted_Σsm = nothing
end

function _pilot_copy(mc)
  pilot = _checkpoint(mc)
  pilot.iterations = 0
  _reset_pilot!(pilot.tuning)
  empty!(pilot.stats)
  return pilot
end

function _freeze_steps(problem::InferenceProblem,plan,steps,chains)
  # Every chain has its own proposal moments. Average the resulting
  # positive definite matrices once, independently of retained sampling.
  return ntuple(length(steps)) do j
    move = steps[j]
    # A manual schedule can retain a parameter step after the user
    # fixes all its parameters. Such a step has no covariance to freeze.
    if move isa UpdateParameters && haskey(first(chains).tuning, j)
      cov = copy(first(chains).tuning[j].covariance)
      for i in 2:length(chains)
        cov .+= chains[i].tuning[j].covariance
      end
      cov ./= length(chains)
      return UpdateParameters(;block=move.block,covariance=cov)
    end
    return move
  end
end

_pilot_steps(problem::InferenceProblem,plan) = plan.moves

function _pilot_steps(fit::MCMC,plan)
  return _schedule_arguments(_ready_schedule(fit,plan.schedule))
end

function _freeze_steps(fit::MCMC,plan,steps,chains)
  initial = Base.front(steps)
  proposals = [_proposal_covariances(mc,initial,1) for mc in chains]
  pooled = ntuple(j -> sum(c -> c[j], proposals)/length(chains),length(initial))
  return (pooled...,last(steps))
end

function _pilot_sweep!(rng,mc,model,n,plan,moves,adapt,monitor)
  interval = adapt ? max(1,div(n,3)) : 0
  schedule = _schedule(plan.problem,moves,plan.options,plan.path_attempts,
                       plan.schedule.automatic_rates,!adapt)
  return _run_block!(rng,mc,model,schedule,GeneticTarget(),n,0;
                     adapt_cov=interval,adapt_until=adapt ? n : 0,monitor=monitor)
end

function _benchmark_plan(fit,plan,seeds,warmup,sweeps)
  problem = _model_only(fit)
  initial = _pilot_steps(problem,plan)
  pilots = _pilot_copy.(fit.markov_chains)
  streams = MersenneTwister.(seeds)
  warm_seconds = @elapsed begin
    for (rng,mc) in zip(streams,pilots)
      _pilot_sweep!(rng,mc,problem,warmup,plan,initial,true,nothing)
      empty!(mc.stats)
    end
  end
  moves = _freeze_steps(problem,plan,initial,pilots)
  traces = [_pilot_trace(fit,plan,plan.estimators,sweeps)]
  sampled = _plan_estimates(fit,plan.questions,String[];prefer_draw=true)
  if sampled != plan.estimators
    push!(traces,_pilot_trace(fit,plan,sampled,sweeps))
  end
  # Compile the recording path on a disposable copy. Do not advance a
  # measured stream or mix this sweep into the batch means.
  prep_seconds = @elapsed _pilot_sweep!(deepcopy(first(streams)),_checkpoint(first(pilots)),
                                      problem,1,plan,moves,false,_pilot_monitor(traces,1))
  for trace in traces
    fill!(trace.cost,zero(UInt64))
  end
  elapsed = @elapsed begin
    for c in eachindex(pilots)
      _pilot_sweep!(streams[c],pilots[c],problem,sweeps,plan,moves,false,_pilot_monitor(traces,c))
    end
  end
  seconds = max(eps(Float64), elapsed-sum(t -> sum(t.cost)/1.e9,traces))
  stats = move_diagnostics((markov_chains=pilots,))
  return (moves=moves,stats=stats,seconds=seconds,warmup=warm_seconds,
          preparation=prep_seconds,traces=traces)
end

# Use non-overlapping batch means on the original clock. For a date or
# source, linearize sum(I*x)/sum(I) as I*(x-mean)/mean(I), so gaps in
# occurrence do not become spurious consecutive observed cases.
function _batch_errors(x,batches)
  n, chains = size(x)
  # Subtract a common calendar offset before scaling. For a range
  # spanning zero, subtracting an endpoint could overflow instead.
  lower, upper = Inf, -Inf
  for y in x
    ismissing(y) && continue
    lower, upper = min(lower,y), max(upper,y)
  end
  lower > upper && return (mean=missing,occurrence=0.0,mcse=missing,
                           occurrence_mcse=missing,flat=true,sparse=true)
  origin = clamp(0.0,lower,upper)
  scale = max(upper-origin,origin-lower)
  iszero(scale) && (scale = 1.0)
  total, used = 0.0, 0
  flat = false
  for c in 1:chains
    first_value = missing
    changed = false
    for i in 1:n
      y = x[i,c]
      ismissing(y) && continue
      ismissing(first_value) && (first_value = y)
      changed |= y != first_value
      used += 1
      total += (y-origin)/scale
    end
    # An absent episode is not a second distinct observation of its date.
    flat |= !changed
  end
  center = total/used
  frequency = used/length(x)
  variation, presence = 0.0, 0.0
  between, between_presence = 0.0, 0.0
  sparse = false
  for c in 1:chains
    chain_sum, chain_hits, occupied = 0.0, 0, 0
    for b in 1:batches
      lo, hi = div((b-1)*n,batches)+1, div(b*n,batches)
      len = hi-lo+1
      residual, hits = 0.0, 0
      for i in lo:hi
        y = x[i,c]
        ismissing(y) && continue
        residual += (y-origin)/scale-center
        hits += 1
      end
      occupied += hits > 0
      variation += (residual/frequency)^2/len
      presence += (hits-len*frequency)^2/len
      chain_sum += residual
      chain_hits += hits
    end
    sparse |= occupied < 2
    between += (chain_sum/frequency/n)^2
    between_presence += (chain_hits/n-frequency)^2
  end
  v = variation/(chains*batches-1)/length(x)
  f = presence/(chains*batches-1)/length(x)
  if chains > 1
    v = max(v,between/(chains*(chains-1)))
    f = max(f,between_presence/(chains*(chains-1)))
  end
  # Equal batch means can occur by chance, particularly for rare
  # indicators. Treat differences at roundoff in the scaled range as
  # unresolved too. Only known constants can win with zero pilot loss.
  error = sqrt(v)*scale
  mcse = sparse || (!flat && (sqrt(v) <= 8eps(Float64) || iszero(error))) ? missing : error
  hit_error = used < length(x) && sqrt(f) <= 8eps(Float64) ? missing : sqrt(f)
  estimate = clamp(muladd(center,scale,origin),lower,upper)
  return (mean=estimate,occurrence=frequency,mcse=mcse,
          occurrence_mcse=hit_error,flat=flat,sparse=sparse)
end

function _question_scale(fit::MCMC{DiseaseGraph},q)
  problem = fit.problem
  q.kind === :date && return problem.model.window[2]-problem.model.window[1]
  if q.kind === :parameter
    prior = getproperty(problem.priors,q.parameter)
    s = try
      std(prior)
    catch err
      err isa MethodError || rethrow()
      NaN
    end
    return 0 < s < Inf ? s : max(1.0,abs(getproperty(problem.parameters,q.parameter)))
  end
  return 1.0
end

function _course_question_prior(fit,q)
  p = first(fit.markov_chains).current.parameters
  j = findfirst(==(q.parameter),_draw_names(fit,p))
  n = length(fit.risk_priors)
  return j <= n ? fit.risk_priors[j] : fit.substitution_model_prior[j-n]
end

function _question_scale(fit::MCMC{S},q) where S<:DiseaseStateSequence
  if q.kind === :date
    bounds = fit.event_extents
    span = bounds.infection[2]-bounds.infection[1]
    if bounds.exposure !== nothing
      span += bounds.exposure[2]-bounds.exposure[1]
    end
    return 0 < span < Inf ? span : 1.0
  end
  if q.kind === :parameter
    prior = _course_question_prior(fit,q)
    return _point_prior(prior) ? 1.0 : sqrt(_proposal_variance(prior))
  end
  return 1.0
end

# Use observation bounds alone. A narrow window given the current
# parents or the other dates can widen in the very next sweep.
function _acquisition_bounds(p::_ReportedCases,i,ordinal)
  p.model.initial[i] == State_S || return nothing
  a, b = _onset_bounds(i,p.law,p.data)
  isfinite(a) && isfinite(b) || return nothing
  latent = p.law.exposure
  return latent === nothing ? (a,b) : (a-latent[2],b-latent[1])
end

function _acquisition_bounds(p::InferenceProblem,i,ordinal)
  g = p.model.graph
  # A transition ordinal only identifies an acquisition ordinal when
  # that transition is the unique way an episode can begin.
  count(t -> t.acquisition,g.transitions) == 1 || return nothing
  for w in p.constraints
    w.individual == i && w.occurrence == ordinal && transition(g,w.transition).acquisition &&
      return (w.lower,w.upper)
  end
  return nothing
end

function _fixed_dates(p,q)
  a = _acquisition_bounds(p,q.person,q.episode)
  a === nothing && return false
  q.kind === :date && return a[1] == a[2]
  b = _acquisition_bounds(p,q.other,q.other_episode)
  # The question is strictly earlier. A tie counts as false.
  return b !== nothing && (a[2] < b[1] || a[1] >= b[2])
end

function _known_constant(p::_ReportedCases,q,method)
  q.kind in (:date,:order) && return _fixed_dates(p,q)
  q.kind in (:ever,:episodes,:infectious) || return false
  q.time === nothing && return true
  if q.kind === :infectious
    obs, ext = p.data, p.law
    if isfinite(obs.infection[q.person])
      a,b = _onset_bounds(q.person,ext,obs)
      a <= q.time < b && return false
    end
    if ext.removal !== nothing && isfinite(obs.removal[q.person])
      a,b = _removal_report_bounds(q.person,ext,obs)
      a <= q.time < b && return false
    end
    return true
  end
  limits = _acquisition_bounds(p,q.person,1)
  return limits === nothing || q.time < limits[1] || q.time >= limits[2]
end

# A perfect positive test in an episode state forces at least one
# acquisition since entry if the person started outside any episode.
# A path may include several acquisitions before the same positive.
function _acquisition_required(problem, i, episode, time=nothing)
  m = problem.model
  g = m.graph
  any(w -> w.individual == i && w.occurrence >= episode &&
           (time === nothing || w.upper <= time) &&
           transition(g,w.transition).acquisition,problem.constraints) && return true
  episode == 1 && !(m.initial[i] in g.episode_states) || return false
  for (law, data) in _observations(problem.law, problem.data)
    law isa VisitSchedule && law.specificity isa Real && law.specificity == 1 &&
      issubset(law.positive_states, g.episode_states) || continue
    for (k, (person, visit)) in enumerate(law.visits)
      person == i && (time === nothing || visit <= time) && data[k] === true && return true
    end
  end
  return false
end

# Dates and attributions condition on an acquisition. A one-pass
# analysis fixes the cases. In a graph fit we need evidence that each
# required episode is present, independently of this pilot's draws.
_known_denominator(::_ReportedCases, q) = !(q.kind in (:route,:reproduction,:callback))
function _known_denominator(problem::InferenceProblem, q)
  q.kind in (:route,:reproduction,:callback) && return false
  q.kind in (:date,:order,:source) || return true
  problem.model.conditioning === :legacy && return true
  fixed(i,n) = !(i in problem.hidden) || _acquisition_required(problem,i,n)
  return fixed(q.person,q.episode) && (q.kind !== :order || fixed(q.other,q.other_episode))
end

_pilot_reference(fit) = isempty(fit.markov_chains) ? nothing : first(fit.markov_chains).current.history

function _pilot_episode_present(fit::MCMC{DiseaseGraph},reference,i,episode)
  p = fit.problem
  episode == 0 && return p.model.initial[i] in p.model.graph.episode_states
  if reference !== nothing && (p.model.conditioning === :legacy || !(i in p.hidden))
    return _acquired_event(reference,i,episode) !== nothing
  end
  return _acquisition_required(p,i,episode)
end

function _pilot_episode_present(fit::MCMC{<:DiseaseStateSequence},reference,i,episode)
  episode == 0 && return fit.model.initial[i] in fit.model.graph.episode_states
  return episode == 1 && fit.starting_states[i] === State_S && isfinite(fit.event_observations.infection[i])
end

function _pilot_cohort_present(fit::MCMC{DiseaseGraph},q)
  p = fit.problem
  from,to,_ = _cohort_question_limits(fit,q)
  from_entry = from === nothing || from <= p.model.window[1]
  fixed_count = p.model.conditioning === :legacy && from_entry && to == p.model.window[2]
  reference = _pilot_reference(fit)
  if reference !== nothing
    for e in acquisitions(reference)
      if (fixed_count || !(e.individual in p.hidden)) &&
         (from === nothing || from < e.time) && e.time <= to
        return true
      end
    end
  end
  for w in p.constraints
    transition(p.model.graph,w.transition).acquisition &&
      (from === nothing || from < w.lower) && w.upper <= to && return true
  end
  return from_entry && any(i -> _acquisition_required(p,i,1,to),eachindex(p.model.initial))
end

function _pilot_cohort_present(fit::MCMC{<:DiseaseStateSequence},q)
  from,to,_ = _cohort_question_limits(fit,q)
  for i in eachindex(fit.starting_states)
    _pilot_episode_present(fit,nothing,i,1) || continue
    from === nothing && to == Inf && return true
    bounds = _acquisition_bounds(fit.problem,i,1)
    bounds === nothing && continue
    lo,hi = bounds
    (from === nothing || from < lo) && hi <= to && return true
  end
  return false
end

function _known_denominator(fit::MCMC,q)
  if q.kind === :route
    # Date proposals can retime these episodes. Consult a start only
    # when the path or its acquisitions are fixed by the fit.
    reference = fit isa MCMC{DiseaseGraph} ? _pilot_reference(fit) : nothing
    return all(r -> _pilot_episode_present(fit,reference,r...),first(q.detail))
  elseif q.kind === :reproduction
    return _pilot_cohort_present(fit,q)
  end
  return _known_denominator(fit.problem,q)
end

# A truly integrated one-person answer can be constant by construction.
# Do not reward a sampled indicator merely for staying on one side.
function _known_constant(problem::InferenceProblem,q,method)
  (q.kind in (:parameter,:callback) || _multi_source_question(q)) && return false
  q.kind in (:date,:order) && _fixed_dates(problem,q) && return true
  q.kind === :ever && _acquisition_required(problem,q.person,1,q.time) && return true
  if q.kind === :source
    return method === :conditional && isempty(problem.hidden) && isempty(problem.priors) &&
           !(problem.model isa EpidemicModel{PhyloILM})
  end
  if q.kind in (:ever,:infectious) && method === :conditional
    return _fixed_status(problem,q.person)
  end
  return !(q.person in problem.hidden) && !(q.other in problem.hidden)
end

function _known_constant(fit::MCMC{DiseaseGraph,M},q,method) where M
  if _multi_source_question(q) && method === :conditional
    return M !== PhyloILM && isempty(fit.problem.hidden) && isempty(fit.problem.priors)
  end
  return _known_constant(fit.problem,q,method)
end

function _known_constant(fit::MCMC{<:DiseaseStateSequence},q,method)
  q.kind === :parameter && return _point_prior(_course_question_prior(fit,q))
  return _known_constant(fit.problem,q,method)
end

function _pilot_strategies(fit::MCMC{DiseaseGraph},qs,risk_update)
  problem = fit.problem
  isempty(problem.hidden) && return [:fixed]
  choices = Symbol[:auto]
  if problem.model.conditioning === :legacy
    push!(choices,:dates)
  else
    _hidden_pins(problem) || push!(choices,:forward)
    push!(choices,:conditional)
  end
  if length(problem.hidden) > 1 && any(_direction_question,qs) &&
     any(t -> t.acquisition,problem.model.graph.transitions)
    push!(choices,:paired)
    _linked_possible(problem.model) && push!(choices,:linked)
    _graph_focus(problem,qs) === nothing || push!(choices,:focused)
  end
  return choices
end

function _pilot_strategies(fit::MCMC{S,M},qs,risk_update) where {S<:DiseaseStateSequence,M}
  automatic = sampling_plan(fit,qs...)
  choices = Symbol[automatic.strategy]
  if automatic.strategy === :sir
    push!(choices,:sir_dates)
  end
  push!(choices,:course,:narrow,:wide)
  if M === PhyloILM
    risk_update === nothing && push!(choices,:joint)
  end
  if any(_direction_question,qs)
    M === PhyloILM && push!(choices,:coupled)
    if _course_pairs(fit)
      M === ILM && push!(choices,:paired)
      push!(choices,:linked)
      _course_focus(fit,qs) === nothing || push!(choices,:focused)
    end
  end
  return choices
end

function _pilot_error(fit,q,method,values,batches,seconds)
  v = _batch_errors(values,batches)
  if v.occurrence == 1 && !_known_denominator(fit,q)
    v = merge(v, (occurrence_mcse=missing,))
  end
  flag = if ismissing(v.mean)
    :absent
  elseif v.sparse || ismissing(v.mcse) || ismissing(v.occurrence_mcse)
    :insufficient
  elseif v.flat
    iszero(v.mcse) && _known_constant(fit,q,method) ? :fixed : :flat
  else
    :varying
  end
  err = flag === :varying ? max(v.mcse/_question_scale(fit,q),v.occurrence_mcse) :
        flag === :fixed ? v.occurrence_mcse : Inf
  return (method=method,v=v,flag=flag,error=err,seconds=seconds)
end

# Each possible best bundle has a largest normalized error among its
# estimates. At that threshold choose the cheapest acceptable estimator
# for every question. This also finds mixed choices without trying every
# assignment of sampled and conditional estimators.
function _best_methods(options,shared=())
  losses = [x.error for row in options for x in row]
  chosen, best = ones(Int,length(options)), (Inf,Inf)
  for threshold in unique(losses)
    isfinite(threshold) || continue
    indices = Int[]
    cost = 0.0
    for row in options
      times = [x.error <= threshold ? x.seconds : Inf for x in row]
      seconds, index = findmin(times)
      cost += seconds
      push!(indices,index)
    end
    isfinite(cost) || continue
    # A conditional method is the first option. Its computation has
    # one shared cost for the whole group and zero marginal cost.
    # Either pay once or use sampled values for every member.
    for (group,seconds) in shared
      any(j -> indices[j] == 1,group) || continue
      if all(j -> length(options[j]) == 2 && options[j][2].error <= threshold,group)
        extra = sum(options[j][2].seconds - options[j][indices[j]].seconds for j in group)
        if extra < seconds
          indices[group] .= 2
          cost += extra
          continue
        end
      end
      cost += seconds
    end
    loss = (threshold^2*cost,cost)
    if loss < best
      chosen, best = indices, loss
    end
  end
  return chosen
end

function _estimator_choices(fit,plan,trial,batches)
  primary = first(trial.traces)
  groups = _question_groups(fit,plan.questions,primary.methods)
  shared = [(g,primary.cost[first(g)]/1.e9) for g in groups if length(g) > 1]
  costs = copy(primary.cost)
  for (g,_) in shared
    costs[first(g)] = 0
  end
  options = map(eachindex(plan.questions)) do j
    q = plan.questions[j]
    choices = filter(t -> t === first(trial.traces) || t.methods[j] !== first(trial.traces).methods[j],
                     trial.traces)
    # Split common sampling time across questions. Every candidate pays
    # once for its schedule as well as for the methods it uses.
    [_pilot_error(fit,q,t.methods[j],view(t.values,:,:,j),batches,
                  trial.seconds/length(plan.questions) +
                  (t === primary ? costs[j] : t.cost[j])/1.e9) for t in choices]
  end
  bundles = unique([ones(Int,length(options)),length.(options),_best_methods(options,shared)])
  return map(bundles) do idx
    bundle = [options[j][idx[j]] for j in eachindex(idx)]
    for (g,seconds) in shared
      k = findfirst(j -> idx[j] == 1,g)
      k === nothing && continue
      j = g[k]
      bundle[j] = merge(bundle[j],(seconds=bundle[j].seconds+seconds,))
    end
    bundle
  end
end

function _compare_pilot!(results,plan,bundle,index)
  cost = sum(x -> x.seconds,bundle)
  loss = 0.0
  for j in eachindex(plan.questions)
    estimate = bundle[j]
    v = estimate.v
    item = cost*estimate.error^2
    push!(results,(index,plan.strategy,plan.path_attempts,_question_label(plan.questions[j]),estimate.method,
                   v.mean,v.occurrence,v.mcse,v.occurrence_mcse,cost,item,estimate.flag))
    loss = max(item,loss)
  end
  return loss,cost
end

# Candidates can share both starts and random streams. Use the sum of
# errors as a conservative scale for a difference, even under dependence.
# A short chain can still underestimate either error.
function _pilot_agreement!(notes,results,selected,nquestions)
  apart(x,dx,y,dy) = abs(x-y) > max(3*(dx+dy),8eps(max(abs(x),abs(y))))
  for j in 1:nquestions
    # Each candidate contributes all questions in the original order.
    i = (selected-1)*nquestions+j
    results.trace[i] in (:fixed,:varying) || continue
    for k in j:nquestions:length(results.trace)
      k == i && continue
      results.trace[k] in (:fixed,:varying) || continue
      value = apart(results.estimate[i],results.mcse[i],
                    results.estimate[k],results.mcse[k])
      chance = apart(results.occurrence[i],results.occurrence_mcse[i],
                     results.occurrence[k],results.occurrence_mcse[k])
      if value || chance
        quantity = value && chance ? "estimate and occurrence probability" :
                value ? "estimate" : "occurrence probability"
        push!(notes,"Pilots $selected and $(results.candidate[k]) disagree on the $quantity for $(results.question[i]). Try longer pilots and inspect individual chains.")
        break
      end
    end
  end
end

function _pilot_candidate(fit::MCMC{DiseaseGraph},qs,s,max_grid,risk_update,batches,attempts,proposals)
  batches === nothing || throw(ArgumentError("event_batches applies to one-pass date proposals"))
  return sampling_plan(fit,qs...;strategy=s,max_grid=max_grid,risk_update=risk_update,
                       path_attempts=attempts,source_proposals=proposals)
end
function _pilot_candidate(fit::MCMC{<:DiseaseStateSequence},qs,s,max_grid,risk_update,batches,attempts,proposals)
  proposals === nothing || throw(ArgumentError("Use source_proposals with a genetic history model"))
  if s in (:sir,:sir_dates) || (s === :auto && sampling_plan(fit,qs...).strategy === :sir)
    return sampling_plan(fit,qs...;strategy=s,risk_update=risk_update,path_attempts=attempts)
  end
  return sampling_plan(fit,qs...;strategy=s,risk_update=risk_update,
                       event_batches=batches,path_attempts=attempts)
end

# Under independent uniform selection each person misses one attempt
# with probability 1 - 1/n. This is expected coverage of path attempts,
# separate from acceptance and from the other moves in the schedule.
_untouched(n,sweeps) = n == 1 ? 0.0 : exp(sweeps*log1p(-1.0/n))

"""
    tune_sampler([rng,] fit, questions...; warmup=64, sweeps=128, batches=8,
                 strategies=nothing, max_grid=100000, risk_update=nothing,
                 event_batches=nothing, path_attempts=nothing, source_proposals=nothing)

Compare compatible schedules on disposable copies of the current
chains. Use several dispersed starts. The caller's chains, stored draws
and adaptation stay untouched. The explicit random generator supplies
pilot seeds. Run the chosen plan with `iterate!(rng,fit,n,result.plan)`.
Pilot sweeps do not count as production warmup. A custom `risk_update`
is held fixed during the comparison. Use a stateless callback and
draw randomness only from its supplied generator. The joint risk and
substitution proposal is unavailable with this option. For one-pass
random walks, `event_batches` fixes the number of shuffled date batches
throughout the comparison and in the selected plan. It does not affect
the SIR Gibbs candidates.

Each pilot adapts Gaussian proposals during `warmup`. The averaged
covariances are frozen before timing. The comparison uses batch-mean
Monte Carlo errors and between-chain disagreement for each requested
estimate and its probability of occurrence. The loss is the worst
squared error times elapsed seconds, including estimation. Errors use
probability or count units, the follow-up length for dates, and prior
standard deviations for parameters where available.

For a related search over parameter blocks in NIMBLE, see
[Turek et al. (2017)](https://doi.org/10.1214/16-BA1008).
Pathogen compares complete schedules for specified questions. See
[Let the computer try several strategies](@ref).

The pilot compares sampled and conditional estimators on the same draws.
It can choose a different method per question. For random path updates,
pass `path_attempts=6` or compare counts with `path_attempts=(1,6)`.
Each schedule has the same number of sweeps. With six attempts
each sweep starts by selecting six people independently with
replacement and trying a path update for each. The timing table shows expected attempts per hidden person and the
expected fraction whose paths receive no attempt in a chain during the
measured sweeps. These figures exclude warmup. Inspect `result.comparisons`,
`result.moves`, `result.timing` and `result.skipped`. A conditional mean
requires the conditioning episode in at least two batches per chain.
A flat chain or absent episode can prevent a ranking. Matching batch
means for a varying answer or occurrence indicator also leave its error
unresolved (`:insufficient`). A conditional question can remain unresolved
even if every pilot draw has a defined answer. Its episode occurrences or
nonempty cohort need to follow from fixed paths or evidence for an
occurrence error of zero. Dates or orders fixed by observation bounds and
parameters with point priors can be identified as constants. If no
comparison is conclusive, the first compatible choice is kept with a warning.

A custom question can return `missing` on an unseen history. If it has
an answer on every pilot draw, the pilot still marks its occurrence
error as unknown. To compare schedules in that case, use related built-in
questions and check the custom quantity on the production draws.

A ranking compares estimated precision per second. Inspect `result.plan.notes`
for disagreement with another candidate. A gap larger than three times
the sum of the two estimated standard errors triggers a warning for the
estimate or its occurrence probability. This screening rule does not
change the ranking. Short runs can underestimate uncertainty or all miss
the same possibilities. Check mixing again on independent production draws.
"""
function tune_sampler(rng::AbstractRNG,fit::MCMC,qs::InferenceQuestion...;
                      warmup::Integer=64,sweeps::Integer=128,batches::Integer=8,
                      strategies=nothing,max_grid::Integer=100000,risk_update=nothing,
                      event_batches=nothing,path_attempts=nothing,source_proposals=nothing)
  isempty(qs) && throw(ArgumentError("Select quantities to monitor"))
  chains = length(fit.markov_chains)
  chains > 0 || throw(ArgumentError("Start the fit before comparing samplers"))
  warmup >= 0 && 2 <= batches <= div(sweeps,2) ||
    throw(ArgumentError("Use nonnegative warmup and at least two batches of at least two sweeps"))
  options = strategies === nothing ? _pilot_strategies(fit,qs,risk_update) : strategies
  plans = SamplingPlan[]
  skipped = DataFrame(strategy=Symbol[],path_attempts=Int[],reason=String[])
  counts = path_attempts isa Union{Tuple,AbstractVector} ? path_attempts : (path_attempts,)
  isempty(counts) && throw(ArgumentError("Choose at least one path attempt count"))
  for name in options, attempts in counts
    plan = try
      _pilot_candidate(fit,qs,name,max_grid,risk_update,event_batches,attempts,source_proposals)
    catch err
      _grid_capacity_error(err) || rethrow()
      push!(skipped,(name,_path_attempts(fit.problem,attempts),err.msg))
      continue
    end
    any(p -> p.strategy === plan.strategy && p.path_attempts == plan.path_attempts,plans) ||
      push!(plans,plan)
  end
  isempty(plans) && throw(ArgumentError("Choose a compatible pilot strategy or increase max_grid"))
  isempty(first(plans).moves) && throw(ArgumentError("No unknown paths, sources or parameters"))
  seeds = [rand(rng,UInt64) for _ in 1:chains]
  results = DataFrame(candidate=Int[],strategy=Symbol[],path_attempts=Int[],
                      question=String[],estimator=Symbol[],
                      estimate=Union{Missing,Float64}[],occurrence=Float64[],
                      mcse=Union{Missing,Float64}[],occurrence_mcse=Union{Missing,Float64}[],
                      seconds=Float64[],loss=Float64[],trace=Symbol[])
  diagnostics = DataFrame(strategy=Symbol[],path_attempts=Int[],chain=Int[],move=String[],
                          kind=Symbol[],attempts=Int[],accepted=Union{Missing,Int}[],
                          changed=Int[],infeasible=Int[],seconds=Float64[])
  timing = DataFrame(strategy=Symbol[],path_attempts=Int[],warmup_and_setup=Float64[],
                     preparation=Float64[],sampling=Float64[],hidden_attempts_per_person=Float64[],
                     expected_unattempted_fraction=Union{Missing,Float64}[])
  best, best_loss, best_cost, index, selected = nothing, Inf, Inf, 0, 0
  for plan in plans
    trial = try
      _benchmark_plan(fit,plan,seeds,warmup,sweeps)
    catch err
      unsupported_table = plan.strategy in (:sir,:sir_dates) &&
                          err isa ArgumentError && err.msg == _SIR_RATE_ERROR
      _grid_capacity_error(err) || unsupported_table || rethrow()
      push!(skipped,(plan.strategy,plan.path_attempts,err.msg))
      continue
    end
    for row in eachrow(trial.stats)
      push!(diagnostics,(plan.strategy,plan.path_attempts,row.chain,row.move,row.kind,row.attempts,
                         row.accepted,row.changed,row.infeasible,row.seconds))
    end
    attempts = plan.path_attempts * Float64(sweeps)
    coverage = attempts > 0 ? attempts/length(fit.problem.hidden) : 0.0
    untouched = attempts > 0 ? _untouched(length(fit.problem.hidden),attempts) : missing
    push!(timing,(plan.strategy,plan.path_attempts,trial.warmup,trial.preparation,
                  trial.seconds,coverage,untouched))
    for bundle in _estimator_choices(fit,plan,trial,batches)
      index += 1
      loss,cost = _compare_pilot!(results,plan,bundle,index)
      if best === nothing || loss < best_loss || (isfinite(loss) && loss == best_loss && cost < best_cost)
        selected,best_loss,best_cost = index,loss,cost
        notes = copy(plan.notes)
        methods = Symbol[x.method for x in bundle]
        if !any(j -> methods[j] === :conditional &&
                     plan.questions[j].kind in (:ever,:infectious),eachindex(methods))
          filter!(s -> !startswith(s,"Status probabilities"),notes)
        end
        best = SamplingPlan(plan.problem,plan.strategy,plan.path_attempts,trial.moves,plan.options,
                            plan.questions,methods,notes,true)
      end
    end
  end
  best === nothing && throw(ArgumentError("No pilot could be run. Check the rate table or increase max_grid."))
  if !isfinite(best_loss)
    push!(best.notes,"Pilot inconclusive. Check for flat chains, unresolved occurrence or identical batch means.")
  else
    _pilot_agreement!(best.notes,results,selected,length(qs))
  end
  if best.path_attempts > 0
    fraction = _untouched(length(fit.problem.hidden),best.path_attempts * Float64(sweeps))
    if fraction >= 0.05
      push!(best.notes,"Expect about $(round(Int,100*fraction))% of hidden people per chain to receive no path attempt in this pilot. Try more sweeps.")
    end
  end
  chains == 1 && push!(best.notes,"A single pilot chain cannot diagnose disagreement between starts.")
  return (plan=best,selected=selected,ranked=isfinite(best_loss),comparisons=results,
          moves=diagnostics,timing=timing,skipped=skipped)
end

tune_sampler(fit::MCMC,qs::InferenceQuestion...;kwargs...) =
  tune_sampler(_default_rng(),fit,qs...;kwargs...)
