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

function _pilot_copy(mc)
  pilot = _checkpoint(mc)
  pilot.iterations = 0
  pilot.adaptation_until = 0
  _reset_pilot!(pilot.tuning)
  empty!(pilot.stats)
  return pilot
end

function _freeze_steps(problem::InferenceProblem,plan,steps,chains)
  # Every chain has its own proposal moments. Average the resulting
  # positive definite matrices once, independently of retained sampling.
  return ntuple(length(steps)) do j
    move = steps[j]
    if move isa RateAllocation && !plan.frozen
      return _freeze_allocation(move,j,chains)
    end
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

function _pilot_sweep!(rng,mc,model,n,plan,moves,adapt,monitor; horizon=n)
  interval = adapt ? max(1,div(horizon,3)) : 0
  schedule = _schedule(plan.problem,moves,plan.options,plan.path_attempts,
                       plan.schedule.automatic_rates,!adapt)
  return _run_block!(rng,mc,model,schedule,model.target,n,0;
                     adapt_cov=interval,adapt_until=adapt ? horizon : 0,monitor=monitor)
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

function _question_scale(fit::MCMC,q)
  problem = fit.problem
  q isa InfectionDate && return problem.model.window[2]-problem.model.window[1]
  if q isa ParameterValue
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

function _acquisition_bounds(p::InferenceProblem,i,ordinal)
  g = p.model.graph
  # A transition ordinal only identifies an acquisition ordinal when
  # that transition is the unique way an episode can begin.
  count(t -> t.acquisition,g.transitions) == 1 || return nothing
  for w in p.constraints.windows
    w.individual == i && w.occurrence == ordinal && _is_acquisition(g,w.transition) &&
      return (w.lower,w.upper)
  end
  return nothing
end

function _fixed_dates(p,q)
  a = _acquisition_bounds(p,q.person,q.episode)
  a === nothing && return false
  q isa InfectionDate && return a[1] == a[2]
  b = _acquisition_bounds(p,q.other,q.other_episode)
  # The question is strictly earlier. A tie counts as false.
  return b !== nothing && (a[2] < b[1] || a[1] >= b[2])
end

# A perfect positive test in an episode state forces at least one
# acquisition since entry if the person started outside any episode.
# A path may include several acquisitions before the same positive.
function _acquisition_required(problem, i, episode, time=nothing)
  m = problem.model
  g = m.graph
  any(w -> w.individual == i && w.occurrence >= episode &&
           (time === nothing || w.upper <= time) &&
           _is_acquisition(g,w.transition),problem.constraints.windows) && return true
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
function _known_denominator(problem::InferenceProblem, q)
  q isa CustomQuestion && return q.always_defined
  q isa Union{TransmissionRoute,ReproductionNumber} && return false
  q isa Union{InfectionDate,Before,InfectedBy} || return true
  problem.model.conditioning === :first_event && return true
  fixed(i,n) = !(i in problem.hidden) || _acquisition_required(problem,i,n)
  return fixed(q.person,q.episode) && (!(q isa Before) || fixed(q.other,q.other_episode))
end

_pilot_reference(fit) = isempty(fit.markov_chains) ? nothing : first(fit.markov_chains).current.history

function _pilot_episode_present(fit::MCMC,reference,i,episode)
  p = fit.problem
  episode == 0 && return p.model.initial[i] in p.model.graph.episode_states
  if reference !== nothing && (p.model.conditioning === :first_event || !(i in p.hidden))
    return _acquired_event(reference,i,episode) !== nothing
  end
  return _acquisition_required(p,i,episode)
end

function _pilot_cohort_present(fit::MCMC,q)
  p = fit.problem
  from,to,_ = _cohort_question_limits(fit,q)
  from_entry = from === nothing || from <= p.model.window[1]
  fixed_count = p.model.conditioning === :first_event && from_entry && to == p.model.window[2]
  reference = _pilot_reference(fit)
  if reference !== nothing
    for e in acquisitions(reference)
      if (fixed_count || !(e.individual in p.hidden)) &&
         (from === nothing || from < e.time) && e.time <= to
        return true
      end
    end
  end
  for w in p.constraints.windows
    _is_acquisition(p.model.graph,w.transition) &&
      (from === nothing || from < w.lower) && w.upper <= to && return true
  end
  return from_entry && any(i -> _acquisition_required(p,i,1,to),eachindex(p.model.initial))
end

function _known_denominator(fit::MCMC,q)
  if q isa TransmissionRoute
    # Date proposals can retime these episodes. Consult a start only
    # when the path or its acquisitions are fixed by the fit.
    reference = _pilot_reference(fit)
    return all(r -> _pilot_episode_present(fit,reference,r...),q.route)
  elseif q isa ReproductionNumber
    return _pilot_cohort_present(fit,q)
  end
  return _known_denominator(fit.problem,q)
end

# A truly integrated one-person answer can be constant by construction.
# Do not reward a sampled indicator merely for staying on one side.
function _known_constant(problem::InferenceProblem,q,method)
  q isa ParameterValue && return _point_prior(problem.priors[q.parameter])
  (q isa CustomQuestion || _multi_source_question(q)) && return false
  q isa Union{InfectionDate,Before} && _fixed_dates(problem,q) && return true
  q isa EverInfected && _acquisition_required(problem,q.person,1,q.time) && return true
  if q isa InfectedBy
    return method === :conditional && isempty(problem.hidden) && isempty(problem.priors) &&
           !(problem.model isa EpidemicModel{PhyloILM})
  end
  if q isa Union{EverInfected,InfectiousAt} && method === :conditional
    return _fixed_status(problem,q.person)
  end
  return !(q.person in problem.hidden) && (!(q isa Before) || !(q.other in problem.hidden))
end

function _known_constant(fit::MCMC{M},q,method) where M
  # With just one uncertain link, summing over that link removes the last
  # source of randomness. More than one link can couple the answer to
  # other parents through the genealogy, even on entirely fixed paths.
  if q isa InfectedBy && method === :conditional && M === PhyloILM &&
     isempty(fit.problem.hidden) && isempty(fit.problem.priors)
    reference = _pilot_reference(fit)
    return reference !== nothing && count(_ -> true, acquisitions(reference)) == 1
  end
  if _multi_source_question(q) && method === :conditional
    return M !== PhyloILM && isempty(fit.problem.hidden) && isempty(fit.problem.priors)
  end
  return _known_constant(fit.problem,q,method)
end

function _pilot_strategies(fit::MCMC,qs,risk_update)
  problem = fit.problem
  isempty(problem.hidden) && return [:fixed]
  _unordered_dates(problem) === nothing || return [:exchange]
  choices = Symbol[:auto]
  if problem.model.conditioning === :first_event || _has_case_roster(problem)
    # Compare complete passes on the same roster. A cheap single-date
    # step can leave most dates untouched throughout a short pilot.
    if _can_plan_case_sweep(problem)
      return _can_use_sir(problem) ? [:sir,:case_pass,:case_sources] : [:case_pass,:case_sources]
    end
    append!(choices,(:dates,:date_batch,:date_pass))
    _has_case_roster(problem) && _can_use_sir(problem) &&
      _date_table_fits(problem) && push!(choices,:sir)
    any(rule -> rule.lower == rule.upper, _durations(problem.constraints)) && return choices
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

# A large pooled error alone can still win if every candidate has trouble
# moving between two regions. Check whether individual chains give mutually
# incompatible answers or occurrence rates. Use the same batch estimator
# as for the pooled comparison, including the gaps between episodes.
function _pilot_chain_conflict(values,batches)
  size(values,2) > 1 || return false
  reports = [_batch_errors(view(values,:,column:column),batches) for column in axes(values,2)]
  for i in eachindex(reports), j in 1:i-1
    left, right = reports[i], reports[j]
    if _pilot_apart(left.mean,left.mcse,right.mean,right.mcse) ||
       _pilot_apart(left.occurrence,left.occurrence_mcse,right.occurrence,right.occurrence_mcse)
      return true
    end
  end
  return false
end

# Even when two estimates share a chain, the sum of their standard
# errors bounds the standard error of their difference. Allow for rounding
# when checking quantities that are known exactly.
function _pilot_apart(left,left_error,right,right_error)
  any(ismissing,(left,left_error,right,right_error)) && return false
  tolerance = max(3 * (left_error + right_error), 8eps(max(abs(left),abs(right))))
  return abs(left-right) > tolerance
end

function _pilot_error(fit,q,method,values,batches,seconds,scale=_question_scale(fit,q))
  v = _batch_errors(values,batches)
  if v.occurrence == 1 && !_known_denominator(fit,q)
    v = merge(v, (occurrence_mcse=missing,))
  end
  flag = if ismissing(v.mean)
    :absent
  elseif v.sparse || ismissing(v.mcse) || ismissing(v.occurrence_mcse)
    :insufficient
  elseif _pilot_chain_conflict(values,batches)
    :conflict
  elseif v.flat
    iszero(v.mcse) && _known_constant(fit,q,method) ? :fixed : :flat
  else
    :varying
  end
  err = flag === :varying ? max(v.mcse/scale,v.occurrence_mcse) :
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
    # A group can use one or both methods. Charge for the recorded
    # parents once if any question needs them. When switching the
    # whole group to recorded parents, pay only the additional cost.
    for (group,primary,alternate) in shared
      used = any(j -> indices[j] == 2,group)
      used && (cost += alternate)
      all(j -> indices[j] == 2,group) && continue
      if all(j -> length(options[j]) == 2 && options[j][2].error <= threshold,group)
        extra = sum(options[j][2].seconds - options[j][indices[j]].seconds for j in group)
        used || (extra += alternate)
        if extra < primary
          indices[group] .= 2
          cost += extra
          continue
        end
      end
      cost += primary
    end
    loss = (threshold^2*cost,cost)
    if loss < best
      chosen, best = indices, loss
    end
  end
  return chosen
end

function _estimator_choices(fit,plan,trial,batches,scales=nothing)
  primary = first(trial.traces)
  groups = _question_groups(fit,plan.questions,primary.methods)
  costs = copy(primary.cost)
  alternate = length(trial.traces) > 1 ? copy(last(trial.traces).cost) : zero(costs)
  # A request explicitly using saved parents already pays for reading
  # the same child's parent. Other requests can reuse that reading.
  if length(trial.traces) > 1
    for g in _question_groups(fit,plan.questions,last(trial.traces).methods)
      any(j -> primary.methods[j] === :draw,g) && (alternate[g] .= 0)
    end
  end
  shared = Tuple{Vector{Int},Float64,Float64}[]
  for g in groups
    length(g) > 1 || continue
    # One source calculation answers every parent question for that
    # episode. For status questions, sampled answers are read separately.
    links = plan.questions[first(g)] isa InfectedBy
    seconds = links ? sum(alternate[g])/1.e9 : 0.
    push!(shared,(g,costs[first(g)]/1.e9,seconds))
    costs[first(g)] = 0
    links && (alternate[g] .= 0)
  end
  options = map(eachindex(plan.questions)) do j
    q = plan.questions[j]
    choices = filter(t -> t === first(trial.traces) || t.methods[j] !== first(trial.traces).methods[j],
                     trial.traces)
    # Split common sampling time across questions. Every candidate pays
    # once for its schedule as well as for the methods it uses.
    [_pilot_error(fit,q,t.methods[j],view(t.values,:,:,j),batches,
                  trial.seconds/length(plan.questions) +
                  (t === primary ? costs[j] : alternate[j])/1.e9,
                  scales === nothing ? _question_scale(fit,q) : scales[j]) for t in choices]
  end
  bundles = unique([ones(Int,length(options)),length.(options),_best_methods(options,shared)])
  return map(bundles) do idx
    bundle = [options[j][idx[j]] for j in eachindex(idx)]
    for (g,first_cost,second_cost) in shared, (method,seconds) in enumerate((first_cost,second_cost))
      iszero(seconds) && continue
      k = findfirst(j -> idx[j] == method,g)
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
  for j in 1:nquestions
    # Each candidate contributes all questions in the original order.
    i = (selected-1)*nquestions+j
    results.trace[i] in (:fixed,:varying) || continue
    for k in j:nquestions:length(results.trace)
      k == i && continue
      results.trace[k] in (:fixed,:varying) || continue
      value = _pilot_apart(results.estimate[i],results.mcse[i],
                    results.estimate[k],results.mcse[k])
      chance = _pilot_apart(results.occurrence[i],results.occurrence_mcse[i],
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

function _pilot_candidate(fit::MCMC,qs,s,max_grid,risk_update,batches,attempts,proposals)
  batches === nothing || throw(ArgumentError("event_batches applies to one-pass date proposals"))
  return sampling_plan(fit,qs...;strategy=s,max_grid=max_grid,risk_update=risk_update,
                       path_attempts=attempts,source_proposals=proposals)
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
draw randomness only from its supplied generator.

Each pilot adapts Gaussian proposals during `warmup`. The averaged
covariances and any scalar walk width selected by [`RateAllocation`](@ref)
are frozen before timing. The comparison uses batch-mean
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
comparison is conclusive, the default schedule is kept if included in
the trial. Otherwise the first compatible choice is kept with a warning.
Only a ranking across schedules carries pilot tuning into production.

A custom question can return `missing` on an unseen history. By default,
the pilot treats its occurrence error as unknown if every pilot draw
has an answer. For a function that returns a number on every supported
history, use [`CustomQuestion`](@ref) with `always_defined=true`. Pathogen
checks this declaration when evaluating the question.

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
  isempty(fit.markov_chains) && throw(ArgumentError("Start the fit before comparing samplers"))
  _check_count(:sweeps,sweeps,4)
  event_batches === nothing || throw(ArgumentError("Use :dates, :date_batch or :date_pass"))
  settings = (;strategies)
  path_attempts === nothing || (settings = merge(settings,(;path_attempts)))
  plan = recommend(rng,fit,qs...;max_grid=max_grid,risk_update=risk_update,
                   source_proposals=source_proposals,
                   pilot=(;warmup,sweeps,batches,refine=0,sampler=settings))
  result = plan.assessment.sampler
  result === nothing && throw(ArgumentError("No unknown paths, sources or parameters"))
  return merge(result,(;plan))
end

function _sampler_candidates(fit,qs;strategies=nothing,max_grid=100000,risk_update=nothing,
                             event_batches=nothing,path_attempts=nothing,source_proposals=nothing)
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
    any(p -> isequal(p.schedule,plan.schedule),plans) || push!(plans,plan)
  end
  isempty(plans) && throw(ArgumentError("Choose a compatible pilot strategy or increase max_grid"))
  isempty(first(plans).moves) && throw(ArgumentError("No unknown paths, sources or parameters"))
  return plans, skipped
end

# Only a schedule that actually changes dates can claim date coverage.
# For k distinct choices per sweep, each date is missed with probability
# 1 - k/n. Multiply over independent shuffles to get the expected fraction.
function _date_coverage(fit,plan,trial,sweeps)
  shifts = filter(m -> m isa Union{ShiftEventTime,CaseTimeSweep},plan.moves)
  known = _has_case_roster(fit.problem) || fit.model.conditioning === :first_event
  exact = count(_sir_step,plan.moves)
  if !known || (isempty(shifts) && exact == 0)
    return (missing,missing,missing,missing,missing,missing)
  end
  n = length(_date_groups(fit.problem,first(fit.markov_chains).current.history))
  k = [m isa CaseTimeSweep ? n : _date_attempts(m.scan,n) for m in shifts]
  if exact > 0
    # The conditional sweep visits every free date. Its diagnostic
    # counts complete sweeps, so individual changes remain unknown.
    untouched = n == 0 ? missing : 0.0
    visits = n*exact + sum(k;init=0)
    return (n,visits,visits*sweeps*length(fit.markov_chains),missing,untouched,untouched)
  end
  untouched = n == 0 ? missing : prod(1 .- k ./ n)^sweeps
  rows = filter(row -> occursin("ShiftEventTime(",row.move) ||
                       occursin("CaseTimeSweep(",row.move),trial.stats)
  observed = n == 0 ? missing : 1 - mean(trial.touched)/n
  return (n,sum(k),sum(rows.attempts),sum(rows.changed),untouched,observed)
end

function _rank_pilots(fit,qs,measured,skipped,batches,sweeps;scales=nothing)
  chains = length(fit.markov_chains)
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
                     expected_unattempted_fraction=Union{Missing,Float64}[],
                     date_groups=Union{Missing,Int}[], dates_per_sweep=Union{Missing,Int}[],
                     date_attempts=Union{Missing,Int}[], date_changes=Union{Missing,Int}[],
                     expected_untouched_dates=Union{Missing,Float64}[],
                     untouched_dates=Union{Missing,Float64}[], trace_bytes=Int[])
  supported = 0
  # Count complete strategies separately from combinations of estimators.
  estimator_comparisons = 0
  applied = nothing
  best, best_loss, best_cost, index, selected = nothing, Inf, Inf, 0, 0
  for (plan,trial) in measured
    for row in eachrow(trial.stats)
      push!(diagnostics,(plan.strategy,plan.path_attempts,row.chain,row.move,row.kind,row.attempts,
                         row.accepted,row.changed,row.infeasible,row.seconds))
    end
    attempts = plan.path_attempts * Float64(sweeps)
    coverage = attempts > 0 ? attempts/length(fit.problem.hidden) : 0.0
    untouched = attempts > 0 ? _untouched(length(fit.problem.hidden),attempts) : missing
    date_work = _date_coverage(fit,plan,trial,sweeps)
    bytes = sum(t -> Base.summarysize(t.values),trial.traces)
    push!(timing,(plan.strategy,plan.path_attempts,trial.warmup,trial.preparation,
                  trial.seconds,coverage,untouched,date_work...,bytes))
    choices = _estimator_choices(fit,plan,trial,batches,scales)
    estimator_comparisons += binomial(length(choices),2)
    comparable = false
    for bundle in choices
      index += 1
      loss,cost = _compare_pilot!(results,plan,bundle,index)
      comparable |= isfinite(loss)
      if best === nothing || loss < best_loss || (isfinite(loss) && loss == best_loss && cost < best_cost)
        selected,best_loss,best_cost = index,loss,cost
        notes = copy(plan.notes)
        methods = Symbol[x.method for x in bundle]
        if !any(j -> methods[j] === :conditional &&
                     plan.questions[j] isa Union{EverInfected,InfectiousAt},eachindex(methods))
          filter!(s -> !startswith(s,"Status probabilities"),notes)
        end
        best = SamplingPlan(plan.problem,plan.strategy,plan.schedule,plan.questions,methods,notes,nothing)
        applied = trial.moves
      end
    end
    supported += comparable
  end
  best === nothing && throw(ArgumentError("No pilot could be run. Check the rate table or increase max_grid."))
  ranked = supported >= 2
  assessed = supported == 1 && length(measured) == 1
  if ranked
    schedule = _schedule(best.problem,applied,best.options,best.path_attempts,
                         best.schedule.automatic_rates,true)
    best = SamplingPlan(best.problem,best.strategy,schedule,best.questions,best.estimators,best.notes,nothing)
  end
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
  return (plan=best,selected=ranked || assessed ? selected : nothing,ranked=ranked,
          assessed=assessed,comparable=supported,schedule_comparisons=binomial(supported,2),
          estimator_comparisons=estimator_comparisons,comparisons=results,
          moves=diagnostics,timing=timing,skipped=skipped)
end

tune_sampler(fit::MCMC,qs::InferenceQuestion...;kwargs...) =
  tune_sampler(_default_rng(),fit,qs...;kwargs...)
