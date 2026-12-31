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

function _pilot_sweep!(rng,mc,model,n,plan,moves,adapt,monitor; horizon=n)
  interval = adapt ? max(1,div(horizon,3)) : 0
  schedule = _with_moves(plan.schedule,moves;frozen=!adapt)
  return _run_block!(rng,mc,model,schedule,model.target,n,0;
                     adapt_cov=interval,adapt_until=adapt ? horizon : 0,monitor=monitor)
end

function _pilot_strategies(fit::MCMC,qs)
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
    # episode. Similarly the conditional counts share one traversal.
    # Charge the full traversal even if only a subset uses it. Counts
    # and status questions read their sampled answers separately.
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

# A coefficient proposal can require another pair traversal. When a
# monitored estimate depends on moving that input, compare some extra
# rate work with spending the same time on new dates. Keep the shorter
# plans first so that their streams and the static fallback are stable.
function _pilot_rate_updates!(plans,problem,qs)
  any(p -> !isempty(p.moves) && last(p.moves) isa RateAllocation,plans) || return
  spec = _allocation_basis(problem)
  any(q -> q isa ParameterValue && q.parameter in spec.inputs,qs) || return
  for i in eachindex(plans)
    plan = plans[i]
    isempty(plan.moves) && continue
    rate = last(plan.moves)
    rate isa RateAllocation || continue
    passes = 6
    moves = (plan.moves[1:end-1]...,RateAllocation(;passes))
    schedule = _with_moves(plan.schedule,moves;frozen=false)
    notes = replace(plan.notes,_allocation_note(rate.passes) => _allocation_note(passes))
    push!(plans,SamplingPlan(problem,plan.strategy,schedule,plan.questions,plan.estimators,notes,nothing))
  end
end

# A candidate groups one schedule with one set of estimators. A
# schedule ID refers to the same seeds and trajectory in every table.
_rate_pass_count(plan) = sum(m -> m isa RateAllocation ? m.passes : 0,plan.moves;init=0)
_pilot_key(plan,id) = (plan.strategy,plan.path_attempts,id,_rate_pass_count(plan))
_pilot_columns() = (strategy=Symbol[],path_attempts=Int[],schedule_id=Int[],rate_passes=Int[])
_pilot_skips() = DataFrame(;strategy=Symbol[],path_attempts=Int[],schedule_id=Union{Missing,Int}[],
                           rate_passes=Union{Missing,Int}[],reason=String[])

function _compare_pilot!(results,plan,bundle,index,key)
  cost = sum(x -> x.seconds,bundle)
  loss = 0.0
  for j in eachindex(plan.questions)
    estimate = bundle[j]
    v = estimate.v
    item = cost*estimate.error^2
    push!(results,(index,key...,_question_label(plan.questions[j]),estimate.method,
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

# Count every random-person path move, including those in a manual
# schedule. A targeted move has no uniform selection probability.
_untouched(n,sweeps) = n == 1 ? 0.0 : exp(sweeps*log1p(-1.0/n))
function _path_coverage(n,plan,sweeps)
  k = plan.path_attempts
  (n == 0 || k == 0) && return 0.,missing
  moves = count(_random_path,plan.moves)
  moves == 0 && return 0.,missing
  passes = moves * Float64(sweeps)
  return passes*k/n,_untouched(n,passes*k)
end

"""
    tune_sampler([rng,] fit, questions...; warmup=64, sweeps=128, batches=8, threaded=false,
                 strategies=nothing, max_grid=100000, risk_update=nothing,
                 event_batches=nothing, path_attempts=nothing, source_proposals=nothing)

Compare compatible schedules on disposable copies of the current
chains. Use several dispersed starts. The caller's chains, stored draws
and adaptation stay untouched. The explicit random generator supplies
pilot seeds. Run the chosen plan with `iterate!(rng,fit,n,result.plan)`.
Pilot sweeps do not count as production warmup. A custom `risk_update`
is held fixed during the comparison. Use a stateless callback and
draw randomness only from its supplied generator.

Set `threaded=true` to compare independent schedules on Julia threads.
Keep shared data read-only and callbacks thread-safe. As in
[`recommend`](@ref), timing and the selected plan can vary. Inspect
`result.threaded` to check whether multiple schedules ran concurrently.

When monitoring an input such as a distance exponent, the default pilot
can compare two and six [`RateAllocation`](@ref) passes. An explicit
`strategies` list keeps the static pass count. Inspect `rate_passes` and
`schedule_id` in `result.timing` to distinguish schedules that share a
date strategy. Use the ID to index `result.seeds` and `result.strategies`.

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
It can choose a different method per question. For a TNILM this includes
introductions, routes and realized reproduction numbers. The pilot times
the mean or probability requested. Constructing a full count distribution
in [`posterior`](@ref) also combines the probabilities across children.
Conditional counts share one traversal of the sources. A mixed choice
is timed conservatively, charging that traversal in full if any count
uses it, even if its cutoff alone would need fewer source evaluations.
For random path updates,
pass `path_attempts=6` or compare counts with `path_attempts=(1,6)`.
Each schedule has the same number of sweeps. With six attempts
each sweep starts by selecting six people independently with
replacement and trying a path update for each. The timing table includes
each random-person path move. It shows the expected attempts per hidden
person and the fraction expected to receive none during measurement.
These figures exclude targeted updates and warmup. When a temporary
network wraps a date move, individual changes are unobserved. The
fraction of untouched dates is also missing unless the schedule
guarantees a complete pass. Inspect `result.comparisons`,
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
                      warmup::Integer=64,sweeps::Integer=128,batches::Integer=8,threaded=false,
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
                   pilot=(;warmup,sweeps,batches,threaded,refine=0,sampler=settings))
  result = plan.assessment.sampler
  result === nothing && throw(ArgumentError("No unknown paths, sources or parameters"))
  return merge(result,(;plan))
end

function _sampler_candidates(fit,qs;strategies=nothing,max_grid=100000,risk_update=nothing,
                             event_batches=nothing,path_attempts=nothing,source_proposals=nothing)
  event_batches === nothing || throw(ArgumentError("Use strategies to compare date traversals"))
  options = strategies === nothing ? _pilot_strategies(fit,qs) : strategies
  plans = SamplingPlan[]
  skipped = _pilot_skips()
  counts = path_attempts isa Union{Tuple,AbstractVector} ? path_attempts : (path_attempts,)
  isempty(counts) && throw(ArgumentError("Choose at least one path attempt count"))
  for name in options, attempts in counts
    plan = try
      sampling_plan(fit,qs...;strategy=name,max_grid,risk_update,
                    path_attempts=attempts,source_proposals)
    catch err
      _grid_capacity_error(err) || rethrow()
      push!(skipped,(name,_path_attempts(fit.problem,attempts),missing,missing,err.msg))
      continue
    end
    any(p -> isequal(p.schedule,plan.schedule),plans) || push!(plans,plan)
  end
  isempty(plans) && throw(ArgumentError("Choose a compatible pilot strategy or increase max_grid"))
  isempty(first(plans).moves) && throw(ArgumentError("No unknown paths, sources or parameters"))
  strategies === nothing && _pilot_rate_updates!(plans,fit.problem,qs)
  return plans, skipped
end

# Only a schedule that actually changes dates can claim date coverage.
# For k distinct choices per sweep, each date is missed with probability
# 1 - k/n. Multiply over independent shuffles to get the expected fraction.
function _date_coverage(fit,plan,trial,sweeps)
  isshift(m) = m isa Union{ShiftEventTime,CaseTimeSweep}
  shifts = filter(isshift,map(_inner_move,plan.moves))
  exact = count(_sir_step,plan.moves)
  known = _has_case_roster(fit.problem) || fit.model.conditioning === :first_event
  if !known || (isempty(shifts) && exact == 0)
    return (missing,missing,missing,missing,missing,missing)
  end
  n = length(_date_groups(fit.problem,first(fit.markov_chains).current.history))
  k = [m isa CaseTimeSweep ? n : _date_attempts(m.scan,n) for m in shifts]
  visits = n*exact + sum(k;init=0)
  full = exact > 0 || any(>=(n),k)
  untouched = n == 0 ? missing : full ? 0.0 : prod(1 .- k ./ n)^sweeps
  # A wrapped or conditional move records a whole pass. We know the
  # number of proposals, but cannot recover the individual changes.
  if exact > 0 || any(m -> m isa WithSources && isshift(m.move),plan.moves)
    attempts = visits*sweeps*length(fit.markov_chains)
    return (n,visits,attempts,missing,untouched,full ? untouched : missing)
  end
  observed = n == 0 ? missing : 1 - mean(row -> row.touched,trial.dates)/n
  return (n,visits,sum(row -> row.attempts,trial.dates),sum(row -> row.changed,trial.dates),untouched,observed)
end

function _rank_pilots(fit,qs,measured,skipped,batches,sweeps;scales=nothing)
  chains = length(fit.markov_chains)
  results = DataFrame(;candidate=Int[],_pilot_columns()...,
                      question=String[],estimator=Symbol[],
                      estimate=Union{Missing,Float64}[],occurrence=Float64[],
                      mcse=Union{Missing,Float64}[],occurrence_mcse=Union{Missing,Float64}[],
                      seconds=Float64[],loss=Float64[],trace=Symbol[])
  diagnostics = DataFrame(;_pilot_columns()...,chain=Int[],move=String[],
                          kind=Symbol[],attempts=Int[],accepted=Union{Missing,Int}[],
                          changed=Int[],infeasible=Int[],seconds=Float64[])
  timing = DataFrame(;_pilot_columns()...,warmup_and_setup=Float64[],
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
    key = _pilot_key(plan,trial.schedule_id)
    for row in eachrow(trial.stats)
      push!(diagnostics,(key...,row.chain,row.move,row.kind,row.attempts,
                         row.accepted,row.changed,row.infeasible,row.seconds))
    end
    coverage,untouched = _path_coverage(length(fit.problem.hidden),plan,sweeps)
    date_work = _date_coverage(fit,plan,trial,sweeps)
    bytes = sum(t -> Base.summarysize(t.values),trial.traces)
    push!(timing,(key...,trial.warmup,trial.preparation,
                  trial.seconds,coverage,untouched,date_work...,bytes))
    choices = _estimator_choices(fit,plan,trial,batches,scales)
    estimator_comparisons += binomial(length(choices),2)
    comparable = false
    for bundle in choices
      index += 1
      loss,cost = _compare_pilot!(results,plan,bundle,index,key)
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
    schedule = _with_moves(best.schedule,applied;frozen=true)
    best = SamplingPlan(best.problem,best.strategy,schedule,best.questions,best.estimators,best.notes,nothing)
  end
  if !isfinite(best_loss)
    push!(best.notes,"Pilot inconclusive. Check for flat chains, unresolved occurrence or identical batch means.")
  else
    _pilot_agreement!(best.notes,results,selected,length(qs))
  end
  chains == 1 && push!(best.notes,"A single pilot chain cannot diagnose disagreement between starts.")
  return (plan=best,selected=ranked || assessed ? selected : nothing,ranked=ranked,
          assessed=assessed,comparable=supported,schedule_comparisons=binomial(supported,2),
          estimator_comparisons=estimator_comparisons,comparisons=results,
          moves=diagnostics,timing=timing,skipped=skipped)
end

tune_sampler(fit::MCMC,qs::InferenceQuestion...;kwargs...) =
  tune_sampler(_default_rng(),fit,qs...;kwargs...)
