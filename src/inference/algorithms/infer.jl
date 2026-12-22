# A supplied plan owns the observation records and parameters it was
# checked against. Never replace those inputs with ones of the same size.
function _input_fit(input::MCMC,plan)
  _check_plan(input,plan)
  return input
end

function _input_fit(model::EpidemicModel,plan)
  p = plan.problem
  !(p isa _ReportedCases) && (model === p.specification || model === p.model) ||
    throw(ArgumentError("Use the model for which the plan was made"))
  return _graph_fit(p)
end

function _input_fit(records::HistoryObservations,plan)
  records.data === plan.problem.data || throw(ArgumentError("Use the observations for this plan"))
  return _input_fit(records.model,plan)
end

# Never reuse a pilot chain's adaptation, counters or saved draws in a
# production fit. An explicitly started fit supplies one state per chain.
function _fresh_starts(rng,base,chains,history,initialization,distributed,progress,max_grid)
  fit = _empty_fit(base)
  previous = base.markov_chains
  if !isempty(previous)
    (chains === nothing || chains == length(previous)) && history === nothing && isempty(initialization) ||
      throw(ArgumentError("A started fit already specifies the number of chains and their initial states"))
    for mc in previous
      start!(rng,fit,mc.current.state)
    end
    return fit
  end
  n = something(chains,4)
  n isa Integer && !(n isa Bool) && n > 0 || throw(ArgumentError("Use a positive number of chains"))
  if fit isa MCMC{DiseaseGraph}
    p = fit.problem
    # Forward simulation cannot hit pinned dates and can struggle with
    # narrow surveillance windows. An explicit history takes precedence.
    guided = history === nothing && fit.model.conditioning === :fixed &&
             (p.law !== nothing || !isempty(p.constraints) || fit.model.genetics !== nothing) &&
             !_fixed_grid_exceeds(p,max_grid)
    method = guided ? GuidedStart(max_grid=max_grid) : :auto
    start = merge((initializer=method,),initialization)
    return start!(rng,fit,n;history=history,distributed=distributed,start...)
  end
  history === nothing || throw(ArgumentError("Use start!(rng, fit, state) for a one-pass starting state"))
  return start!(rng,fit,n;progress=progress,distributed=distributed,initialization...)
end

function _check_coverage(fit,plan)
  p = fit.problem
  (p isa _ReportedCases || fit.model.conditioning !== :fixed || isempty(p.hidden)) && return
  p.nmax > 0 || return
  pinned = Set(w.individual for w in p.constraints if w.lower == w.upper)
  for i in p.hidden
    isempty(fit.model.graph.outgoing[fit.model.initial[i]]) && continue
    covered = any(plan.schedule.moves) do move
      step = move isa WithSources ? move.move : move
      return (step isa ConditionalPath && step.individual in (0,i)) ||
             (step isa ResamplePath && !(i in pinned))
    end
    covered || throw(ArgumentError("Include a path update for hidden person $i. Use ConditionalPath for exact event dates."))
  end
end

function _production(rng,fit,plan,algorithm,options,warmup,sweeps,save_every,distributed,progress)
  n = something(sweeps,1000)
  w = something(warmup,min(250,div(n,2)))
  n > 0 && w >= 0 || throw(ArgumentError("Use positive sweeps and nonnegative warmup"))
  save_every >= 0 || throw(ArgumentError("save_every must be nonnegative"))
  run = (distributed=distributed,progress=progress)
  if algorithm === :tempering
    tuning = plan.assessment === nothing ? nothing : plan.assessment.tempering
    defaults = tuning === nothing ? NamedTuple() : (powers=tuning.powers,swap_every=tuning.swap_every)
    settings = merge(defaults,options)
    result = TemperedMCMC(rng,fit,plan;settings...)
    iterate!(result,w;save_every=0,run...)
    iterate!(result,n;save_every=save_every,run...)
    return result
  end
  isempty(options) || throw(ArgumentError("Use a schedule to configure ordinary MCMC"))
  result = typeof(fit)(fit.problem,fit.markov_chains,plan)
  adapt = plan.frozen ? 0 : w
  iterate!(result,w,plan;adapt_until=adapt,save_every=0,run...)
  iterate!(result,n,plan;save_every=save_every,run...)
  return result
end

"""
    infer([rng,] input, [plan]; questions=(), algorithm=:mcmc, chains=4,
          warmup=nothing, sweeps=nothing, save_every=1, history=nothing,
          initialization=(;), options=(;), distributed=false, progress=false, ...)

Fit an epidemic model, observations or an [`MCMC`](@ref) specification.
Pass an inspected [`recommend`](@ref) plan or give questions, priors, data
and planning options here. The result keeps its `plan`. Use
`posterior_estimates(result)` for its questions or supply new ones.

For chains, the defaults are 1,000 production sweeps and half that number
(up to 250) for warmup. These are starting budgets. Verify agreement
across chains and precision for the questions that matter. Only row one
(initialization) and selected production states are saved. The default
`burnin=1` removes initialization. Thinning uses absolute sweep numbers,
including warmup. Ordinary MCMC adapts only during warmup unless a pilot
already froze the settings. To continue, use `iterate!(fit,n,fit.plan)`.

Supply `history` for fixed people or a known starting history. Extra
`initialization` keywords go to [`start!`](@ref). For a fixed window with
observations and no starting history, the default tries [`GuidedStart`](@ref)
when fixed boundaries fit the grid budget. A started input supplies its
current states, one per chain. Its draws and streams remain unchanged.

For genetic inference, `algorithm=:tempering` returns [`TemperedMCMC`](@ref).
Use `options=(powers=(1.,0.5,0.),swap_every=5)` or a tempering pilot.
`algorithm=:smc` returns a [`ParticleFit`](@ref) using [`annealed_smc`](@ref).
Here `sweeps` counts updates at each power (default one). Set, for example,
`options=(particles=128,)`. SMC uses neither chains nor warmup. Choose
particle settings in advance or with a separate pilot.
"""
function infer(rng::AbstractRNG,input::_Study,plan::Union{Nothing,SamplingPlan}=nothing;
               questions=nothing,algorithm::Symbol=:mcmc,chains=nothing,
               warmup::Union{Nothing,Integer}=nothing,sweeps::Union{Nothing,Integer}=nothing,
               save_every::Integer=1,history=nothing,initialization::NamedTuple=NamedTuple(),
               options::NamedTuple=NamedTuple(),distributed::Bool=false,progress::Bool=false,kwargs...)
  algorithm in (:mcmc,:tempering,:smc) || throw(ArgumentError("Choose :mcmc, :tempering or :smc"))
  if plan === nothing
    base,settings = _setup(input;kwargs...)
  else
    questions === nothing && isempty(kwargs) ||
      throw(ArgumentError("The plan already specifies the model inputs, questions and schedule"))
    base,settings = _input_fit(input,plan),NamedTuple()
  end
  algorithm === :mcmc || base.model isa EpidemicModel{PhyloILM} ||
    throw(ArgumentError("Tempering and annealing require sequence evidence"))
  if algorithm === :smc
    any(k -> k in (:history,:sweeps),keys(options)) &&
      throw(ArgumentError("Pass history and sweeps directly to infer"))
    chains === nothing && warmup === nothing && save_every == 1 && isempty(initialization) &&
      !distributed && !progress ||
      throw(ArgumentError("Use particle options for SMC. Chain controls apply only to MCMC runs."))
    plan === nothing && (plan = recommend(rng,base;questions=questions,settings...))
    return annealed_smc(rng,base,plan;history=history,sweeps=something(sweeps,1),options...)
  end
  if plan === nothing && !(haskey(settings,:pilot) && !isempty(settings.pilot))
    plan = recommend(rng,base;questions=questions,settings...)
  end
  plan === nothing || _check_coverage(base,plan)
  max_grid = haskey(settings,:max_grid) ? settings.max_grid :
             plan !== nothing && plan.assessment !== nothing ?
             plan.assessment.capabilities.conditional_grid_limit : 100000
  fit = _fresh_starts(rng,base,chains,history,initialization,distributed,progress,max_grid)
  if plan === nothing
    plan = recommend(rng,fit;questions=questions,settings...)
    _check_coverage(fit,plan)
  end
  return _production(rng,fit,plan,algorithm,options,warmup,sweeps,save_every,distributed,progress)
end
infer(input::_Study,args...;kwargs...) = infer(_default_rng(),input,args...;kwargs...)
