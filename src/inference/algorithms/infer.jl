# A supplied plan owns the observation records and parameters it was
# checked against. Never replace those inputs with ones of the same size.
_input_fit(problem::InferenceProblem, plan) = _input_fit(MCMC(problem), plan)

function _input_fit(input::MCMC,plan)
  _check_plan(input,plan)
  return input
end

function _input_fit(model::EpidemicModel,plan)
  p = plan.problem
  (model === p.specification || model === p.model) ||
    throw(ArgumentError("Use the model for which the plan was made"))
  return _graph_fit(p)
end

function _input_fit(records::HistoryObservations,plan)
  records.data === plan.problem.data || throw(ArgumentError("Use the observations for this plan"))
  return _input_fit(records.model,plan)
end

# Never reuse a pilot chain's adaptation, counters or saved draws in a
# production fit. An explicitly started fit supplies one state per chain.
function _fresh_starts(rng,base,chains,history,initialization,distributed,threaded,max_grid)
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
  _check_count(:chains,n,1)
  options = _start_options(fit.problem,history,max_grid,initialization)
  return start!(rng,fit,n;history,distributed,threaded,options...)
end

_check_coverage(fit::MCMC,plan) = _check_coverage(fit.problem,plan)

function _check_coverage(p::InferenceProblem,plan)
  (p.model.conditioning !== :fixed || _has_case_roster(p) || isempty(p.hidden)) && return
  p.nmax > 0 || return
  pinned = Set(w.individual for w in p.constraints.windows if w.lower == w.upper)
  for i in p.hidden
    isempty(p.model.graph.outgoing[p.model.initial[i]]) && continue
    covered = any(move -> updates_path(move,i,i in pinned),plan.schedule.moves)
    covered || throw(ArgumentError("Include a path update for hidden person $i. Use ConditionalPath for exact event dates."))
  end
end

function _production(rng,fit,plan,algorithm,options,warmup,sweeps,save_every,run)
  n = Int(something(sweeps,1000))
  w = Int(something(warmup,min(250,div(n,2))))
  n > 0 && w >= 0 || throw(ArgumentError("Use positive sweeps and nonnegative warmup"))
  save_every >= 0 || throw(ArgumentError("save_every must be nonnegative"))
  if algorithm === :tempering
    result = TemperedMCMC(rng,fit,plan;options...)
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
          initialization=(;), options=(;), distributed=false, threaded=false, progress=false, ...)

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

For several chains, start Julia with e.g. `julia --threads=4` and set
`threaded=true` to share the study data in one process. This setting
applies to independent chains or temperature ladders during fitting.
It leaves pilot selection unchanged. Use thread-safe callbacks and
moves, keep shared inputs read-only and use each supplied RNG. For
worker processes use `distributed=true` and load Pathogen and any named
callbacks on all workers.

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
               options::NamedTuple=NamedTuple(),distributed::Bool=false,threaded::Bool=false,
               progress::Bool=false,kwargs...)
  _chain_scheduler(distributed,threaded)
  run = (;distributed,threaded,progress)
  algorithm in (:mcmc,:tempering,:smc) || throw(ArgumentError("Choose :mcmc, :tempering or :smc"))
  if plan === nothing
    study,settings = _setup(input;kwargs...)
    base = study isa MCMC ? study : MCMC(study)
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
      !distributed && !threaded && !progress ||
      throw(ArgumentError("Use particle options for SMC. Chain controls apply only to MCMC runs."))
    if get(settings,:pilot,nothing) !== nothing && !isempty(settings.pilot) && isempty(base.markov_chains)
      throw(ArgumentError("For SMC, run recommend on a separately started pilot fit and pass its plan to infer"))
    end
    plan === nothing && (plan = recommend(rng,base;questions=questions,settings...))
    steps = something(sweeps,1)
    steps > 0 && _check_coverage(base,plan)
    return annealed_smc(rng,base,plan;history=history,sweeps=steps,options...)
  end
  if plan === nothing
    plan = recommend(rng,base;questions=questions,chains=chains,history=history,
                     initialization=initialization,settings...)
    # A pilot has already consumed the initialization inputs once.
    if plan.starts !== nothing
      history,initialization = nothing,NamedTuple()
    end
  end
  _check_coverage(base,plan)
  if plan.chains !== nothing
    chains === nothing || chains == plan.chains ||
      throw(ArgumentError("The plan already specifies $(plan.chains) chains"))
    chains = plan.chains
  end
  if plan.starts === nothing
    max_grid = plan.assessment === nothing ? 100000 : plan.assessment.capabilities.conditional_grid_limit
    fit = _fresh_starts(rng,base,chains,history,initialization,distributed,threaded,max_grid)
  else
    history === nothing && isempty(initialization) ||
      throw(ArgumentError("The plan already supplies complete starting states"))
    fit = _empty_fit(base)
    for state in plan.starts
      start!(rng,fit,state)
    end
  end
  return _production(rng,fit,plan,algorithm,options,warmup,sweeps,save_every,run)
end
infer(input::_Study,args...;kwargs...) = infer(_default_rng(),input,args...;kwargs...)
