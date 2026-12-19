# Store the quantities being compared, never a pilot's complete draw
# history. All estimator alternatives see exactly the same trajectory.
mutable struct _PilotTrace{F}
  fit::F
  questions::Vector{InferenceQuestion}
  methods::Vector{Symbol}
  values::Array{Union{Missing,Float64},3}
  cost::UInt64
end

function _pilot_trace(fit,plan,methods,n)
  data = Array{Union{Missing,Float64}}(undef,n,length(fit.markov_chains),length(methods))
  return _PilotTrace(fit,plan.questions,methods,data,UInt64(0))
end

function _pilot_record!(trace,draw,i,c)
  start = time_ns()
  for j in eachindex(trace.questions)
    trace.values[i,c,j] = _question_value(trace.fit,draw,trace.questions[j],trace.methods[j])
  end
  trace.cost += time_ns()-start
end

function _pilot_monitor(traces,c)
  i = 0
  return function (draw)
    i += 1
    for trace in traces
      _pilot_record!(trace,draw,i,c)
    end
  end
end

function _pilot_copy(mc)
  pilot = _checkpoint(mc)
  pilot.iterations = 0
  empty!(pilot.tuning)
  empty!(pilot.stats)
  return pilot
end

function _freeze_steps(steps,chains)
  # Every chain has its own proposal moments. Average the resulting
  # positive definite matrices once, independently of retained sampling.
  return ntuple(length(steps)) do j
    move = steps[j]
    if move isa UpdateParameters && move.covariance !== nothing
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

function _pilot_sweep!(rng,mc,problem,n,moves,adapt,monitor)
  interval = adapt ? max(1,div(n,3)) : 0
  return _history_sweeps!(rng,mc,problem,n,moves,0,interval,adapt ? n : 0,
                          1.e-6,false,nothing,monitor)
end

function _benchmark_plan(fit,plan,seeds,warmup,sweeps)
  problem = fit.problem
  pilots = _pilot_copy.(fit.markov_chains)
  streams = MersenneTwister.(seeds)
  warm_seconds = @elapsed begin
    for (rng,mc) in zip(streams,pilots)
      _pilot_sweep!(rng,mc,problem,warmup,plan.moves,true,nothing)
      empty!(mc.stats)
    end
  end
  moves = _freeze_steps(plan.moves,pilots)
  traces = [_pilot_trace(fit,plan,plan.estimators,sweeps)]
  sampled = _plan_estimates(fit,plan.questions,String[];prefer_draw=true)
  if sampled != plan.estimators
    push!(traces,_pilot_trace(fit,plan,sampled,sweeps))
  end
  # Compile the recording path on a disposable copy. Do not advance a
  # measured stream or mix this sweep into the batch means.
  prep_seconds = @elapsed _pilot_sweep!(deepcopy(first(streams)),_checkpoint(first(pilots)),
                                      problem,1,moves,false,_pilot_monitor(traces,1))
  for trace in traces
    trace.cost = UInt64(0)
  end
  elapsed = @elapsed begin
    for c in eachindex(pilots)
      _pilot_sweep!(streams[c],pilots[c],problem,sweeps,moves,false,_pilot_monitor(traces,c))
    end
  end
  seconds = max(0.0, elapsed-sum(t -> t.cost/1.e9,traces))
  stats = move_diagnostics((markov_chains=pilots,))
  return (moves=moves,stats=stats,seconds=seconds,warmup=warm_seconds,
          preparation=prep_seconds,traces=traces)
end

# Use non-overlapping batch means on the original clock. For a date or
# source, linearize sum(I*x)/sum(I) as I*(x-mean)/mean(I), so gaps in
# occurrence do not become spurious consecutive observed cases.
function _batch_errors(x,batches)
  n, chains = size(x)
  total, used = 0.0, 0
  stationary = false
  for c in 1:chains
    changed = false
    for i in 1:n
      y = x[i,c]
      changed |= !isequal(x[1,c],y)
      ismissing(y) && continue
      used += 1
      total += y
    end
    stationary |= !changed
  end
  used > 0 || return (mean=missing,occurrence=0.0,mcse=missing,occurrence_mcse=missing,flat=true)
  center = total/used
  frequency = used/length(x)
  variation, presence = 0.0, 0.0
  between, between_presence = 0.0, 0.0
  for c in 1:chains
    chain_sum, chain_hits = 0.0, 0
    for b in 1:batches
      lo, hi = div((b-1)*n,batches)+1, div(b*n,batches)
      len = hi-lo+1
      residual, hits = 0.0, 0
      for i in lo:hi
        y = x[i,c]
        ismissing(y) && continue
        residual += y-center
        hits += 1
      end
      variation += (residual/frequency)^2/len
      presence += (hits-len*frequency)^2/len
      chain_sum += residual
      chain_hits += hits
    end
    between += (chain_sum/frequency/n)^2
    between_presence += (chain_hits/n-frequency)^2
  end
  v = variation/(chains*batches-1)/length(x)
  f = presence/(chains*batches-1)/length(x)
  if chains > 1
    v = max(v,between/(chains*(chains-1)))
    f = max(f,between_presence/(chains*(chains-1)))
  end
  return (mean=center,occurrence=frequency,mcse=sqrt(v),occurrence_mcse=sqrt(f),flat=stationary)
end

function _question_scale(problem,q)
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

# A truly integrated one-person answer can be constant by construction.
# Do not reward a sampled indicator merely for staying on one side.
function _known_constant(problem,q,method)
  q.kind === :parameter && return false
  if q.kind === :source
    return method === :conditional && isempty(problem.hidden) && isempty(problem.priors) &&
           !(problem.model isa EpidemicModel{PhyloILM})
  end
  if q.kind in (:ever,:infectious) && method === :conditional
    return problem.hidden == [q.person] && isempty(problem.priors)
  end
  return !(q.person in problem.hidden) && !(q.other in problem.hidden)
end

function _pilot_strategies(fit,qs)
  problem = fit.problem
  isempty(problem.hidden) && return [:fixed]
  choices = Symbol[:auto]
  if problem.model.conditioning === :legacy
    push!(choices,:dates)
  else
    _hidden_pins(problem) || push!(choices,:forward)
    push!(choices,:conditional)
  end
  if length(problem.hidden) > 1 && any(q -> q.kind in (:order,:source),qs) &&
     any(t -> t.acquisition,problem.model.graph.transitions)
    push!(choices,:paired)
    _decomposed(problem.model) && push!(choices,:linked)
  end
  return choices
end

function _compare_pilot!(results,plan,trial,trace,index,batches)
  cost = trial.seconds+trace.cost/1.e9
  loss = 0.0
  for j in eachindex(plan.questions)
    q, method = plan.questions[j],trace.methods[j]
    v = _batch_errors(view(trace.values,:,:,j),batches)
    flag = if ismissing(v.mean)
      :absent
    elseif v.flat
      _known_constant(plan.problem,q,method) ? :fixed : :flat
    else
      :varying
    end
    scale = _question_scale(plan.problem,q)
    error = flag in (:absent,:flat) ? Inf : max(v.mcse/scale,v.occurrence_mcse)
    item = cost*error^2
    push!(results,(index,plan.strategy,_question_label(q),method,v.mean,v.occurrence,
                   v.mcse,v.occurrence_mcse,cost,item,flag))
    loss = max(item,loss)
  end
  return loss,cost
end

"""
    tune_sampler([rng,] fit, questions...; warmup=64, sweeps=128, batches=8,
                 strategies=nothing)

Compare compatible graph schedules on disposable copies of the current
chains. Use several dispersed starts. The caller's chains, stored draws
and adaptation stay untouched. The explicit random generator supplies
pilot seeds. Run the chosen plan with `iterate!(rng,fit,n,result.plan)`.
Pilot sweeps do not count as production warmup.

Each pilot adapts Gaussian proposals during `warmup`. The averaged
covariances are frozen before timing. The comparison uses batch-mean
Monte Carlo errors and between-chain disagreement for each requested
estimate and its probability of occurrence. The loss is the worst
squared error times elapsed seconds, including estimation. Errors use
probability or count units, the follow-up length for dates, and prior
standard deviations for parameters where available.

Inspect `result.comparisons`, `result.moves` and `result.timing`. A flat
chain or absent conditioning episode can prevent a ranking. In that case
the first compatible choice is kept with a warning. Timings and short-run
errors can be noisy. Check mixing again on independent production draws.
"""
function tune_sampler(rng::AbstractRNG,fit::MCMC{DiseaseGraph},qs::InferenceQuestion...;
                      warmup::Integer=64,sweeps::Integer=128,batches::Integer=8,
                      strategies=nothing)
  isempty(qs) && throw(ArgumentError("Select quantities to monitor"))
  chains = length(fit.markov_chains)
  chains > 0 || throw(ArgumentError("Start the fit before comparing samplers"))
  warmup >= 0 && 2 <= batches <= div(sweeps,2) ||
    throw(ArgumentError("Use nonnegative warmup and at least two batches of at least two sweeps"))
  options = strategies === nothing ? _pilot_strategies(fit,qs) : strategies
  plans = SamplingPlan[]
  for name in options
    plan = sampling_plan(fit,qs...;strategy=name)
    any(p -> p.strategy === plan.strategy,plans) || push!(plans,plan)
  end
  isempty(plans) && throw(ArgumentError("Choose at least one strategy"))
  isempty(first(plans).moves) && throw(ArgumentError("No unknown paths, sources or parameters"))
  seeds = [rand(rng,UInt64) for _ in 1:chains]
  results = DataFrame(candidate=Int[],strategy=Symbol[],question=String[],estimator=Symbol[],
                      estimate=Union{Missing,Float64}[],occurrence=Float64[],
                      mcse=Union{Missing,Float64}[],occurrence_mcse=Union{Missing,Float64}[],
                      seconds=Float64[],loss=Float64[],trace=Symbol[])
  diagnostics = DataFrame(strategy=Symbol[],chain=Int[],move=String[],kind=Symbol[],
                          attempts=Int[],accepted=Union{Missing,Int}[],changed=Int[],
                          infeasible=Int[],seconds=Float64[])
  timing = DataFrame(strategy=Symbol[],warmup_and_setup=Float64[],preparation=Float64[],
                     sampling=Float64[],hidden_attempts_per_person=Float64[])
  best, best_loss, best_cost, index, selected = nothing, Inf, Inf, 0, 0
  for plan in plans
    trial = _benchmark_plan(fit,plan,seeds,warmup,sweeps)
    for row in eachrow(trial.stats)
      push!(diagnostics,(plan.strategy,row.chain,row.move,row.kind,row.attempts,
                         row.accepted,row.changed,row.infeasible,row.seconds))
    end
    haspath = any(m -> m isa Union{ResamplePath,ConditionalPath},plan.moves)
    coverage = haspath ? sweeps/length(fit.problem.hidden) : 0.0
    push!(timing,(plan.strategy,trial.warmup,trial.preparation,trial.seconds,coverage))
    for trace in trial.traces
      index += 1
      loss,cost = _compare_pilot!(results,plan,trial,trace,index,batches)
      if best === nothing || loss < best_loss || (isfinite(loss) && loss == best_loss && cost < best_cost)
        selected,best_loss,best_cost = index,loss,cost
        notes = copy(plan.notes)
        if trace.methods != plan.estimators
          filter!(s -> !startswith(s,"Status probabilities"),notes)
        end
        best = SamplingPlan(plan.problem,plan.strategy,trial.moves,plan.options,
                            plan.questions,trace.methods,notes,true)
      end
    end
  end
  if !isfinite(best_loss)
    push!(best.notes,"Pilot inconclusive. Check flat chains and missing episodes before trusting estimates.")
  end
  chains == 1 && push!(best.notes,"A single pilot chain cannot diagnose disagreement between starts.")
  return (plan=best,selected=selected,ranked=isfinite(best_loss),comparisons=results,
          moves=diagnostics,timing=timing)
end

tune_sampler(fit::MCMC{DiseaseGraph},qs::InferenceQuestion...;kwargs...) =
  tune_sampler(_default_rng(),fit,qs...;kwargs...)
