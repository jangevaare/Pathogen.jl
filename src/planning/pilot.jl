# One deadline covers validation, initialization, warmup, estimation and any
# optional stages. Reading it never advances the simulation's random stream.
_monotonic_seconds() = time_ns() / 1e9
struct _PilotBudget{C}
  clock::C
  started::Float64
  seconds::Float64
end
_elapsed(budget) = budget.clock() - budget.started
_remaining(budget) = budget.seconds - _elapsed(budget)
_expired(budget) = _remaining(budget) <= 0

struct _PilotExpired <: Exception end
_check_budget(budget) = _expired(budget) && throw(_PilotExpired())

function _check_count(name, count, minimum=0)
  count isa Integer && !(count isa Bool) && minimum <= count <= typemax(Int) ||
    throw(ArgumentError("Use an integer of at least $minimum for $name"))
  return Int(count)
end

function _pilot_limits(pilot, supplied)
  pilot isa NamedTuple || throw(ArgumentError("Supply pilot settings as a named tuple"))
  for name in keys(pilot)
    name in (:seconds,:attempts,:alternatives,:refine,:warmup,:sweeps,:batches,:sampler,:transmission,
             :tempering,:scales,:threaded) || throw(ArgumentError("Unknown pilot setting $name"))
    if name in (:sampler,:transmission,:tempering)
      pilot[name] isa NamedTuple || throw(ArgumentError("Use a named tuple for $name settings"))
    end
  end
  sampler = get(pilot,:sampler,NamedTuple())
  for key in keys(sampler)
    key in (:warmup,:sweeps,:batches,:strategies,:path_attempts,:scales) ||
      throw(ArgumentError("Unknown sampler setting $key"))
  end
  for stage in (sampler,get(pilot,:transmission,NamedTuple()),get(pilot,:tempering,NamedTuple()))
    for key in intersect(keys(stage), keys(pilot))
      stage[key] == pilot[key] || throw(ArgumentError("Conflicting pilot limits for $key"))
    end
  end
  threaded = get(pilot,:threaded,false)
  threaded isa Bool || throw(ArgumentError("Use true or false for threaded"))
  seconds = get(pilot,:seconds,Inf)
  seconds isa Real && !(seconds isa Bool) && Float64(seconds) > 0 &&
    (!haskey(pilot,:seconds) || isfinite(Float64(seconds))) ||
    throw(ArgumentError("The pilot time in seconds must be finite and positive"))
  settings = merge(pilot,sampler)
  attempts = _check_count(:attempts,get(pilot,:attempts,1000),1)
  alternatives = _check_count(:alternatives,get(pilot,:alternatives,1))
  refine = _check_count(:refine,get(pilot,:refine,supplied ? 0 : 4))
  warmup = _check_count(:warmup,get(settings,:warmup,64))
  sweeps = _check_count(:sweeps,get(settings,:sweeps,128))
  batches = _check_count(:batches,get(settings,:batches,8),2)
  sweeps == 0 || batches <= div(sweeps,2) ||
    throw(ArgumentError("Each measured batch needs at least two sweeps. Use sweeps=0 to prepare only starts."))
  return (;seconds=Float64(seconds), attempts, alternatives, refine, warmup, sweeps, batches, threaded)
end

function _comparison_scales(fit, questions, pilot)
  supplied = get(get(pilot,:sampler,NamedTuple()),:scales,get(pilot,:scales,nothing))
  scales = supplied === nothing ? [_question_scale(fit,q) for q in questions] : collect(supplied)
  length(scales) == length(questions) && all(x -> x isa Real && !(x isa Bool) && 0 < Float64(x) < Inf,scales) ||
    throw(ArgumentError("Give one finite positive scale for each question in the requested order"))
  return Float64.(scales)
end

function _start_options(problem, history, max_grid, initialization)
  initialization isa NamedTuple || throw(ArgumentError("Use a named tuple for initialization"))
  for key in keys(initialization)
    key in (:initializer,:parameters,:sources,:attempts) ||
      throw(ArgumentError("Unknown initialization option $key"))
  end
  attempts = _check_count(:attempts,get(initialization,:attempts,1000),1)
  initializer = get(initialization,:initializer,:auto)
  # A narrow interval or exact date needs a guided draw, including when
  # some neighbours' complete paths have already been supplied as evidence.
  guided = history === nothing && problem.model.conditioning === :fixed &&
           (!isempty(problem.constraints) || problem.law !== nothing ||
            problem.model.genetics !== nothing || problem.evidence.fixed_paths !== nothing) &&
           (problem.evidence.fixed_paths !== nothing || !_fixed_grid_exceeds(problem,max_grid))
  if initializer === :auto
    initializer = guided ? GuidedStart(max_grid=max_grid, refinement=0) : :simulation
  end
  initializer isa GuidedStart || initializer === :simulation ||
    throw(ArgumentError("Choose :auto, GuidedStart() or :simulation as the initializer"))
  return (;initializer,attempts,parameters=get(initialization,:parameters,nothing),
          sources=get(initialization,:sources,nothing))
end

# Generated starts already have an independent score. Between validation
# points we still check the path constraints and target power. A change to
# fixed parameters requires a fresh score under the receiving study.
function _pilot_supported(fit,draw; full=_checked_incremental(fit.problem.model,draw.history),
                          checkpoint=false)
  problem = fit.problem
  if full || _fit_parameters(problem,draw) !== draw.parameters
    # After an initial independent check, validate built-in refinement
    # like any other checkpoint. Rebuild from the initial conditions.
    if checkpoint && _checked_incremental(problem.model,draw.history;checkpoint=true)
      return isfinite(logtarget(fit,replay(fit,draw;incremental=true)))
    end
    return isfinite(logtarget(fit,draw.state))
  end
  return _fit_support(problem,draw.history) === nothing && isfinite(logtarget(fit,draw.components))
end

# Try one chain at a time and go back to a failed chain on the next pass.
# The search cannot spend its whole budget polishing the first success.
function _prepare_starts(rng, base, chains, budget, limits, supplied, history, options)
  fit = _empty_fit(base)
  seeds = rand(rng, UInt64, chains)
  attempts = zeros(Int, chains)
  failed = fill("", chains)
  streams = MersenneTwister.(seeds)
  pending = trues(chains)
  resize!(fit.markov_chains, chains)
  for pass in 1:limits.attempts
    for chain in eachindex(pending)
      pending[chain] || continue
      _expired(budget) && break
      attempts[chain] += 1
      try
        stream = streams[chain]
        if supplied === nothing
          initial = _start_history(stream, base.problem, history, options.parameters, 1,
                                   options.initializer, options.sources; search=true)
        else
          initial = _checked_chain(base, supplied[chain], stream)
        end
        full = supplied !== nothing || _checked_incremental(base.problem.model,initial.current.history)
        _pilot_supported(base,initial.current;full) ||
          throw(ArgumentError("The initial state has zero probability under the fitted problem"))
        fit.markov_chains[chain] = initial
        pending[chain] = false
      catch err
        err isa StartExhausted || rethrow()
        failed[chain] = err.reason
      end
    end
    !any(pending) && break
    _expired(budget) && break
  end
  if any(pending)
    ready = count(!,pending)
    reason = "Found $ready of $chains supported starting states. The search ended before all chains were ready."
    throw(StartExhausted(reason, attempts, failed, _elapsed(budget)))
  end
  alternatives = zeros(Int,chains)
  replaced = falses(chains)
  if supplied === nothing && history === nothing && chains > 1
    _separate_starts!(fit,streams,budget,limits,options,attempts,alternatives,replaced)
  end
  return fit, (;seeds, attempts, failures=failed, alternatives, replaced)
end

# Compare starts in units of the study window and the spread of each
# parameter's prior. Different event counts, orders or parents distinguish
# two histories even when an event has the same calendar date in both.
# The maximum change is capped at one. A joint density is never used to
# rank states that might contain different numbers of unknown dates.
function _start_distance(fit,left,right)
  length(left.history) == length(right.history) || return 1.0
  same_ids = true
  distance = 0.0
  from,to = fit.model.window
  for (a,b) in zip(left.history,right.history)
    a.transition == b.transition && a.individual == b.individual || return 1.0
    same_ids &= a.id == b.id
    distance = max(distance,abs(a.time-b.time)/(to-from))
  end
  _sources_changed(left,right,same_ids) && return 1.0
  for name in keys(fit.problem.priors)
    scale = _question_scale(fit,ParameterValue(name))
    distance = max(distance,abs(left.parameters[name]-right.parameters[name])/scale)
  end
  return min(1.0,distance)
end

function _separate_starts!(fit,streams,budget,limits,options,attempts,alternatives,replaced)
  chains = fit.markov_chains
  problem = fit.problem
  isempty(problem.hidden) && isempty(problem.priors) && fit.model isa EpidemicModel{ILM} && return
  # Leave the first successful chain as a reference. For every next chain
  # retain the option furthest from its nearest predecessor. Rotate the
  # search so each chain gets a chance before trying a second alternative.
  for pass in 1:min(limits.alternatives,limits.attempts-1), i in 2:length(chains)
    _expired(budget) && return
    attempts[i] + alternatives[i] >= limits.attempts && continue
    separation(draw) = minimum(_start_distance(fit,draw,chains[j].current) for j in 1:i-1)
    current = separation(chains[i].current)
    current == 1 && continue
    alternatives[i] += 1
    candidate = try
      _start_history(streams[i],problem,nothing,options.parameters,1,
                     options.initializer,options.sources;search=true)
    catch err
      err isa StartExhausted || rethrow()
      continue
    end
    separation(candidate.current) > current || continue
    _pilot_supported(fit,candidate.current) || continue
    chains[i] = candidate
    replaced[i] = true
  end
end

function _refine_starts!(fit, plan, limits, budget)
  model = _model_only(fit)
  counts = zeros(Int, length(fit.markov_chains))
  # With a deadline any sweep can be the last one. Otherwise check the
  # independent replay once at the end of built-in refinement, retaining
  # a full check after each sweep of a user-supplied schedule.
  every = isfinite(budget.seconds) || plan.strategy === :manual
  for pass in 1:limits.refine, (index,chain) in enumerate(fit.markov_chains)
    _expired(budget) && return counts
    _pilot_sweep!(chain.chain_rng,chain,model,1,plan,plan.moves,false,nothing)
    _pilot_supported(fit,chain.current;full=every || pass == limits.refine,
                     checkpoint=plan.strategy !== :manual) ||
      error("A refinement sweep returned a state outside the posterior support")
    counts[index] += 1
  end
  return counts
end

# Compare epidemiological identity, not a history's local editing numbers.
# A forced common path is appropriate. Repeated movable paths deserve a note.
function _duplicate_starts(fit)
  chains = fit.markov_chains
  return [(i,j) for i in eachindex(chains) for j in 1:i-1
          if _start_distance(fit,chains[i].current,chains[j].current) <= sqrt(eps(Float64))]
end

# Every candidate receives the same states and independent streams. Each
# monitor persists across chunks and appends on the measured sweep clock.
# Warmup never calls a monitor. No pilot saves a growing list of histories.
mutable struct _PilotCursor{P,C,T}
  plan::P
  chains::C
  seeds::Vector{UInt64}
  streams::Vector{MersenneTwister}
  moves::Tuple
  traces::T
  monitors::Vector{Function}
  warmup::Float64
  preparation::Float64
  sampling::Float64
  measured::Int
  horizon::Int
  exclusion::Union{Nothing,String}
end

function _pilot_cursor(rng, fit, plan, limits)
  chains = _pilot_copy.(fit.markov_chains)
  seeds = rand(rng, UInt64, length(chains))
  # Counts and routes normally reuse the saved network. With no
  # sequence evidence we can also integrate over parents for every
  # child, and compare both estimates on exactly the same histories.
  primary = copy(plan.estimators)
  if fit.model isa EpidemicModel{TNILM}
    for (j,q) in enumerate(plan.questions)
      q isa _MultipleSources && q.estimator === :auto && (primary[j] = :conditional)
    end
  end
  traces = [_pilot_trace(fit,plan,primary,limits.sweeps)]
  sampled = _plan_estimates(fit,plan.questions,String[];prefer_draw=true)
  sampled == primary || push!(traces,_pilot_trace(fit,plan,sampled,limits.sweeps))
  monitors = Function[_pilot_monitor(traces,i) for i in eachindex(chains)]
  return _PilotCursor(plan,chains,seeds,MersenneTwister.(seeds),plan.moves,traces,
                      monitors,0.,0.,0.,0,limits.warmup,nothing)
end

function _prepare_measurement!(cursor, model)
  cursor.moves = _freeze_steps(model,cursor.plan,cursor.moves,cursor.chains)
  for chain in cursor.chains
    empty!(chain.stats)
  end
  # Compile on a disposable copy. The first measured value will overwrite
  # the preparation row and will be charged exactly once to the estimator.
  try
    cursor.preparation = @elapsed _pilot_sweep!(deepcopy(first(cursor.streams)),
      _checkpoint(first(cursor.chains)),model,1,cursor.plan,cursor.moves,false,
      _pilot_monitor(cursor.traces,1))
  finally
    for trace in cursor.traces
      fill!(trace.cost,zero(UInt64))
    end
  end
end

# A grid may fit the known records but overflow when a random path
# adds too many jumps. Exclude that whole trial, never just the long
# history. Other errors (including user callbacks) must remain visible.
function _try_trial(f,cursor)
  try
    return f()
  catch err
    table = cursor.plan.strategy in (:sir,:case_pass,:case_sources) &&
            err isa ArgumentError && err.msg == _DATE_RATE_ERROR
    table || _grid_capacity_error(err) || rethrow()
    cursor.exclusion = err.msg
    return nothing
  end
end

function _restore_costs!(cursor,previous)
  for (trace,times) in zip(cursor.traces,previous)
    copyto!(trace.cost,times)
  end
end

# Keep the costs of the last complete prefix on interruption or exclusion.
# Extra transitions still count against the wall-clock budget.
function _balanced_round!(cursors, model, budget, round, steps, warmup, cost)
  stats = isfinite(budget.seconds) ? [[deepcopy(c.stats) for c in x.chains] for x in cursors] : nothing
  costs = [[copy(t.cost) for t in cursor.traces] for cursor in cursors]
  elapsed = zeros(length(cursors))
  for offset in eachindex(cursors)
    index = mod1(round+offset-1,length(cursors))
    cursor = cursors[index]
    cursor.exclusion === nothing || continue
    for chain in eachindex(cursor.chains)
      if _expired(budget)
        foreach(_restore_costs!,cursors,costs)
        for (candidate,previous) in zip(cursors,stats), (mc,saved) in zip(candidate.chains,previous)
          mc.stats = saved
        end
        return false
      end
      monitor = warmup ? nothing : cursor.monitors[chain]
      seconds = _try_trial(cursor) do
        @elapsed _pilot_sweep!(cursor.streams[chain],cursor.chains[chain],model,steps,
          cursor.plan,cursor.moves,warmup && !cursor.plan.frozen,monitor; horizon=cursor.horizon)
      end
      if seconds === nothing
        _restore_costs!(cursor,costs[index])
        break
      end
      elapsed[index] += cost === nothing ? seconds : cost(cursor.plan.strategy,chain,steps,warmup)
    end
  end
  for (cursor,seconds) in zip(cursors,elapsed)
    cursor.exclusion === nothing || continue
    if warmup
      cursor.warmup += seconds
    else
      cursor.sampling += seconds
      cursor.measured += steps
    end
  end
  return true
end

function _run_balanced!(cursors, model, budget, total, warmup, cost, threaded=false)
  if threaded && total > 0
    # Only fixed work can finish independently. Keep the chains of a
    # schedule together because their monitors share estimator costs.
    _threaded_map(eachindex(cursors)) do i
      _run_balanced!(view(cursors,i:i),model,budget,total,warmup,cost)
    end
    return total  # all non-excluded schedules completed this stage
  end
  completed, round = 0, 0
  started = budget.clock()
  while completed < total && any(c -> c.exclusion === nothing,cursors)
    round += 1
    # A fixed-work experiment can amortize allocating the proposal workspace.
    # With a deadline, check the remaining time before every single sweep.
    steps = isfinite(budget.seconds) ? 1 : min(total-completed,16)
    if isfinite(budget.seconds) && completed > 0
      next_round = (budget.clock() - started) / completed
      _remaining(budget) < next_round && break
    end
    _balanced_round!(cursors,model,budget,round,steps,warmup,cost) || break
    completed += steps
  end
  return completed
end

function _measured_trial(cursor,schedule_id)
  traces = [_PilotTrace(t.fit,t.questions,t.methods,t.values[1:cursor.measured,:,:],t.cost)
            for t in cursor.traces]
  seconds = max(eps(Float64),cursor.sampling - sum(t -> sum(t.cost)/1e9,traces))
  dates = map(cursor.chains) do chain
    ids = Set{Int}()
    attempts = changed = 0
    for step in values(chain.stats)
      step.attempted_dates === nothing && continue
      union!(ids,step.attempted_dates)
      attempts += step.attempts
      changed += step.changed
    end
    (;touched=length(ids),attempts,changed)
  end
  return (schedule_id=schedule_id,moves=cursor.moves,dates=dates,stats=move_diagnostics((markov_chains=cursor.chains,)),
          seconds=seconds,warmup=cursor.warmup,preparation=cursor.preparation,traces=traces)
end

# Keep only numbers from the pilot. The sampler's private histories,
# random streams, caches and closures must never travel with a plan.
# Report extra work separately when a deadline interrupts a round.
function _pilot_records(cursors)
  effort = DataFrame(;_pilot_columns()...,chain=Int[],
                     warmup=Int[],measured=Int[],included=Int[])
  traces = DataFrame(;_pilot_columns()...,index=Int[],
                     question=String[],estimator=Symbol[],seconds=Float64[],
                     values=Matrix{Union{Missing,Float64}}[])
  for (id,cursor) in enumerate(cursors)
    plan = cursor.plan
    key = _pilot_key(plan,id)
    for (index,chain) in enumerate(cursor.chains)
      warmup = min(chain.iterations,cursor.horizon)
      push!(effort,(key...,index,warmup,
                    chain.iterations-warmup,cursor.measured))
    end
    primary = first(cursor.traces)
    for trace in cursor.traces, index in eachindex(trace.questions)
      method = trace.methods[index]
      trace !== primary && method === primary.methods[index] && continue
      values = trace.values[1:cursor.measured,:,index]
      push!(traces,(key...,index,
                    _question_label(trace.questions[index]),method,trace.cost[index]/1e9,values))
    end
  end
  return (;effort,traces)
end

# Resolve effort against the common roster before starting any proposal.
# With two dates, a batch already visits both. With one date, a shuffled
# pass is the single-date proposal under another name.
function _distinct_work(fit,plans,skipped)
  if !any(p -> any(m -> m isa ShiftEventTime,p.moves),plans)
    return plans
  end
  n = length(_date_groups(fit.problem,first(fit.markov_chains).current.history))
  work(m) = m isa ShiftEventTime ? (:shift,m.width,_date_attempts(m.scan,n)) : m
  seen = Any[]
  unique_plans = SamplingPlan[]
  for plan in plans
    key = (plan.path_attempts,plan.schedule.automatic_rates,plan.frozen,map(work,plan.moves))
    if key in seen
      push!(skipped,(_pilot_key(plan,missing)...,"Same updates on the $n movable date groups"))
    else
      push!(seen,key)
      push!(unique_plans,plan)
    end
  end
  return unique_plans
end

# A time limit can interrupt the search before the first trial or after
# some candidates have failed. Respect the caller's list in both cases.
function _pilot_fallback(base,plans)
  return any(p -> isequal(p.schedule,base.schedule),plans) ? base : first(plans)
end

function _compare_schedules(rng,fit,base,plans,skipped,limits,scales,budget,cost)
  _expired(budget) && return (_pilot_fallback(base,plans),nothing)
  plans = _distinct_work(fit,plans,skipped)
  model = _model_only(fit)
  cursors = [_pilot_cursor(rng,fit,plan,limits) for plan in plans]
  # A shared deadline needs one clock and a common, interruptible round.
  threaded = limits.threaded && !isfinite(budget.seconds) &&
             Threads.nthreads() > 1 && length(cursors) > 1
  warmed = _run_balanced!(cursors,model,budget,limits.warmup,true,cost,threaded)
  measured = 0
  if warmed == limits.warmup && !_expired(budget)
    for cursor in cursors
      _expired(budget) && break
      cursor.exclusion === nothing && _try_trial(() -> _prepare_measurement!(cursor,model),cursor)
    end
    measured = _run_balanced!(cursors,model,budget,limits.sweeps,false,cost,threaded)
  end
  for (id,c) in enumerate(cursors)
    c.exclusion === nothing && continue
    push!(skipped,(_pilot_key(c.plan,id)...,c.exclusion))
  end
  valid = findall(c -> c.exclusion === nothing,cursors)
  isempty(valid) && throw(ArgumentError("No schedule finished. Check the rates or increase max_grid."))
  base = _pilot_fallback(base,view(plans,valid))
  work = (;strategies=[p.strategy for p in plans],rate_passes=_rate_pass_count.(plans),
          warmup=warmed,rounds=measured,threaded,
          seeds=[c.seeds for c in cursors],scales,
          _pilot_records(cursors)...)
  if measured < 2 * limits.batches
    return base, merge(work,(ranked=false,assessed=false,selected=nothing,
         comparable=0,schedule_comparisons=0,estimator_comparisons=0,comparisons=DataFrame(),
         timing=DataFrame(),moves=DataFrame(),skipped=skipped))
  end
  trials = [(cursors[i].plan,_measured_trial(cursors[i],i)) for i in valid]
  result = _rank_pilots(fit,base.questions,trials,skipped,limits.batches,measured;scales=scales)
  report = merge(work,Base.structdiff(result,NamedTuple{(:plan,)}))
  if result.ranked || result.assessed
    return result.plan,report
  end
  # Keep the untuned moves and estimators on an incomplete comparison.
  return base,report
end

function _comparison_plans(fit,plan,pilot,limits,explicit,max_grid,risk_update)
  settings = get(pilot,:sampler,NamedTuple())
  skipped = _pilot_skips()
  if limits.sweeps == 0 || isempty(plan.questions) || isempty(plan.moves)
    return SamplingPlan[], skipped
  end
  if explicit
    any(k -> k in (:strategies,:path_attempts),keys(settings)) &&
      throw(ArgumentError("A supplied schedule fixes the proposals. Omit candidate strategies and attempt counts."))
    return [plan], skipped
  end
  attempts = plan.path_attempts == 0 ? nothing : plan.path_attempts
  parents = fit.model isa EpidemicModel{PhyloILM} ? last(plan.moves).proposals : nothing
  candidates,skipped = _sampler_candidates(fit,Tuple(plan.questions);max_grid=max_grid,risk_update=risk_update,
    path_attempts=get(settings,:path_attempts,attempts),source_proposals=parents,
    strategies=get(settings,:strategies,nothing))
  if get(settings,:strategies,nothing) === nothing && _has_case_roster(fit.problem)
    reason = _sir_exclusion(fit.problem)
    if reason === nothing && !_date_table_fits(fit.problem)
      reason = "The SIR rate table would exceed 64 MiB per chain."
    end
    reason === nothing || push!(skipped,(:sir,0,missing,missing,reason))
  end
  return candidates,skipped
end

function _pilot_stages(fit,plan,pilot,limits)
  stages = NamedTuple()
  for name in (:transmission,:tempering)
    haskey(pilot,name) || continue
    options = merge((warmup=limits.warmup,sweeps=limits.sweeps),pilot[name])
    if name === :transmission
      fit.model isa EpidemicModel{ILM} &&
        throw(ArgumentError("A transmission pilot needs retained links"))
      _check_count(:sweeps,options.sweeps,2)
      allowed = (:warmup,:sweeps,:max_pairs,:max_sources,:max_cases,:max_assignments,
                 :source_proposals,:min_present,:threshold,:clock,:people,:min_correlation)
      for key in keys(options)
        key in allowed || throw(ArgumentError("Unknown transmission pilot setting $key"))
        if key in (:threshold,:min_correlation)
          options[key] isa Real && 0 <= options[key] <= 1 ||
            throw(ArgumentError("Use $key between zero and one"))
        elseif !(key in (:clock,:people))
          _check_count(key,options[key])
        end
      end
      # Run the same checks as the eventual transmission pilot now.
      # Invalid requests must be reported even if the shared deadline
      # leaves no time to reach this optional stage.
      people = get(options,:people,nothing)
      clock_move = _clock_pilot(fit.problem, get(options,:clock,:auto), people)
      people !== nothing && clock_move === nothing &&
        throw(ArgumentError("Selecting people requires an estimated clock"))
      1 <= get(options,:min_present,1) <= options.sweeps ||
        throw(ArgumentError("Set min_present between one and the number of pilot sweeps"))
    else
      fit.model isa EpidemicModel{PhyloILM} ||
        throw(ArgumentError("A temperature pilot needs sequence evidence"))
      _powered_schedule(fit,plan)
      all(k -> k in (:warmup,:sweeps,:powers,:swap_every,:passes,:spacing,:distributed),keys(options)) ||
        throw(ArgumentError("Unknown temperature pilot setting"))
      get(options,:distributed,false) isa Bool ||
        throw(ArgumentError("Set distributed to true or false for a temperature pilot"))
      _check_count(:warmup,options.warmup)
      _check_count(:passes,get(options,:passes,2),2)
      interval = _check_count(:swap_every,get(options,:swap_every,5),1)
      powers = _ladder_powers(get(options,:powers,(1.,0.5,0.2,0.)))
      div(_check_count(:sweeps,options.sweeps),interval) >= (length(powers) == 2 ? 1 : 2) ||
        throw(ArgumentError("Allow enough sweeps to try every temperature exchange"))
      get(options,:spacing,:auto) in (:auto,:swaps,:distance) ||
        throw(ArgumentError("Use :auto, :swaps or :distance for temperature spacing"))
    end
    stages = merge(stages, NamedTuple{(name,)}((options,)))
  end
  return stages
end

function _optional_pilots!(notes,rng,fit,plan,stages,budget)
  transmission = tempering = nothing
  check = isfinite(budget.seconds) ? () -> _check_budget(budget) : nothing
  for (stage,settings) in pairs(stages)
    try
      _check_budget(budget)
      if stage === :transmission
        result = tune_transmission(rng,fit,plan;check_budget=check,settings...)
        # Screening a new move does not measure its accuracy per second.
        # Preserve the last checked schedule until that comparison is made.
        transmission = (diagnostics=result.diagnostics,moves=result.moves,
          clock=result.clock,seeds=result.seeds,proposed=result.plan.schedule,verified=false)
        push!(notes,"Transmission diagnostics are available. The proposed combination was not ranked, so the schedule is unchanged.")
      else
        result = tune_tempering(rng,fit,plan;check_budget=check,settings...)
        tempering = (powers=result.powers,swap_every=result.swap_every,
                     exchanges=result.exchanges,seeds=result.seeds)
      end
    catch err
      err isa _PilotExpired || rethrow()
      push!(notes,"The shared time budget ended before the $stage pilot finished.")
    end
  end
  return transmission,tempering
end
