# A scientific model may already have been bound to records. Split off
# fitting inputs once, before making any computational decisions.
const _Study = Union{MCMC,EpidemicModel,HistoryObservations}

_setup(fit::MCMC;kwargs...) = (fit,(;kwargs...))
function _setup(records::HistoryObservations;kwargs...)
  haskey(kwargs,:data) && throw(ArgumentError("The observations already supply the data"))
  return _setup(records.model;data=records.data,kwargs...)
end
function _setup(model::EpidemicModel; data=nothing,samples=nothing,parameters=NamedTuple(),
                priors=NamedTuple(),substitution_parameters=(),hidden=eachindex(model.initial),
                constraints=EventWindow[],nmax=typemax(Int),kwargs...)
  fit = MCMC(model;data=data,samples=samples,parameters=parameters,priors=priors,
             substitution_parameters=substitution_parameters,hidden=hidden,
             constraints=constraints,nmax=nmax)
  return fit,(;kwargs...)
end

function _requests(qs,questions)
  if questions !== nothing
    isempty(qs) || throw(ArgumentError("Supply the questions once"))
    qs = questions isa InferenceQuestion ? (questions,) : questions
  elseif length(qs) == 1 && first(qs) isa Union{Tuple,AbstractVector}
    qs = first(qs)
  end
  all(q -> q isa InferenceQuestion,qs) || throw(ArgumentError("Supply epidemiological questions"))
  return Tuple(qs)
end

# Default rules describe computational effort, not statistical power.
# Never estimate an epidemic from a chain's arbitrary initial state.
function _planning_notes(cap,profile,plan)
  obs = profile.observed
  notes = String[]
  if cap.recurrence && cap.episode_counts === :potentially_variable
    push!(notes,"A person can acquire more than once. Check occurrence, event counts and dates separately.")
  end
  if plan.strategy in (:focused,:linked)
    push!(notes,"A small change of date may leave the transmission direction fixed. A reversal can change both together.")
  end
  if cap.sequences
    records = obs.sequences
    push!(notes,"Sequences cover $(records.people) of $(obs.roster) people. " *
                "Recheck dates, parents and clock parameters together.")
  end
  if plan.strategy in (:sir,:sir_dates)
    push!(notes,"The dense SIR rate table uses $(cap.exact_sir_table_bytes) bytes per active chain.")
  end
  if !ismissing(profile.pilot)
    p = profile.pilot
    push!(notes,"$(p.draws) supplied pilot histories reached a peak of $(p.peak_infectious.minimum) " *
                "to $(p.peak_infectious.maximum) infectious people. These are preliminary estimates.")
  end
  return notes
end

function _preliminary(fit,qs,cap,profile,schedule,strategy,max_grid,risk_update,
                      path_attempts,event_batches,source_proposals,link_rate,reversals)
  if schedule !== nothing
    schedule isa Schedule || throw(ArgumentError("Supply a Schedule of complete moves"))
    strategy === :auto && all(isnothing,(risk_update,path_attempts,event_batches,
                                        source_proposals,link_rate,reversals)) ||
      throw(ArgumentError("Specify movement settings in the supplied schedule"))
    return sampling_plan(fit,schedule,qs...),String[]
  end
  rec = _planning_recommendation(fit,cap,profile,qs;path_attempts=path_attempts,
                                 event_batches=event_batches,source_proposals=source_proposals)
  if fit isa MCMC{DiseaseGraph}
    all(isnothing,(event_batches,link_rate,reversals)) ||
      throw(ArgumentError("Date batches and SIR sweep settings apply to a one-pass fit"))
    requested = path_attempts === nothing ? rec.path_attempts : path_attempts
    parents = source_proposals === nothing ? rec.source_proposals : source_proposals
    plan = sampling_plan(fit,qs...;strategy=strategy,risk_update=risk_update,max_grid=max_grid,
                         path_attempts=requested,source_proposals=parents)
  else
    source_proposals === nothing || throw(ArgumentError("Use source_proposals with a genetic history model"))
    plan = sampling_plan(fit,qs...;strategy=strategy,risk_update=risk_update,
                         event_batches=event_batches,path_attempts=path_attempts,
                         link_rate=link_rate,reversals=reversals)
  end
  return plan,rec.notes
end

function _sampler_pilot(rng,fit,qs,base,settings,max_grid,risk_update,event_batches)
  parents = nothing
  if fit isa MCMC{DiseaseGraph,PhyloILM}
    parents = last(base.moves).proposals
  end
  attempts = base.path_attempts == 0 ? nothing : base.path_attempts
  defaults = (max_grid=max_grid,risk_update=risk_update,event_batches=event_batches,
              path_attempts=attempts,source_proposals=parents)
  options = merge(defaults,settings)
  result = tune_sampler(rng,fit,qs...;options...)
  report = (selected=result.selected,ranked=result.ranked,comparisons=result.comparisons,
            moves=result.moves,timing=result.timing,skipped=result.skipped)
  return result.plan,report
end

function _recommend(rng,fit,qs; schedule=nothing,strategy::Symbol=:auto,
                    max_grid::Integer=100000,risk_update=nothing,path_attempts=nothing,
                    event_batches=nothing,link_rate=nothing,reversals=nothing,
                    source_proposals=nothing,pilot_draws=(),household=nothing,
                    covariate_contrasts=NamedTuple(),pilot::NamedTuple=NamedTuple())
  all(k -> k in (:sampler,:transmission,:tempering) && getproperty(pilot,k) isa NamedTuple,
      keys(pilot)) || throw(ArgumentError("Use named settings for sampler, transmission or tempering pilots"))
  isempty(pilot) || !isempty(fit.markov_chains) ||
    throw(ArgumentError("Start chains for private pilots first, or pass pilot settings to infer"))
  if source_proposals !== nothing
    source_proposals isa Integer && !(source_proposals isa Bool) &&
      0 <= source_proposals < typemax(Int) || throw(ArgumentError("Use a nonnegative source proposal count"))
  end
  cap = model_capabilities(fit;max_grid=max_grid)
  profile = outbreak_profile(fit;pilot_draws=pilot_draws,household=household,
                             covariate_contrasts=covariate_contrasts)
  plan, notes = _preliminary(fit,qs,cap,profile,schedule,strategy,max_grid,risk_update,
                             path_attempts,event_batches,source_proposals,link_rate,reversals)
  sampler = transmission = tempering = nothing
  if haskey(pilot,:sampler)
    schedule === nothing && strategy === :auto && link_rate === nothing && reversals === nothing ||
      throw(ArgumentError("Use a sampler pilot to compare strategies before choosing one"))
    plan,sampler = _sampler_pilot(rng,fit,qs,plan,pilot.sampler,max_grid,risk_update,event_batches)
    # A pilot can change the number of attempts and the kind of date
    # proposal. The selected plan carries its own reasons and settings.
    empty!(notes)
    push!(notes,"Compared $(nrow(sampler.timing)) schedules on private copies. " *
                "Inspect pilot precision and cost in plan.assessment.sampler.")
  end
  if haskey(pilot,:transmission)
    trial = tune_transmission(rng,fit,plan;pilot.transmission...)
    transmission = (diagnostics=trial.diagnostics,moves=trial.moves,clock=trial.clock,seeds=trial.seeds)
    plan = trial.plan
  end
  if haskey(pilot,:tempering)
    trial = tune_tempering(rng,fit,plan;pilot.tempering...)
    tempering = (powers=trial.powers,swap_every=trial.swap_every,exchanges=trial.exchanges,seeds=trial.seeds)
    push!(notes,"Use sequence powers $(trial.powers) for tempering. Check exchanges and complete round trips.")
  end
  append!(notes,_planning_notes(cap,profile,plan))
  if plan.frozen
    push!(notes,"The proposal settings are fixed for production. Verify mixing with independent chains.")
  elseif tempering !== nothing
    push!(notes,"Only the temperature settings are fixed by this pilot. Ordinary MCMC can still adapt during warmup.")
  end
  assessment = (capabilities=cap,outbreak=profile,sampler=sampler,
                transmission=transmission,tempering=tempering)
  return SamplingPlan(plan.problem,plan.strategy,plan.schedule,plan.questions,plan.estimators,
                      unique([plan.notes;notes]),assessment)
end

"""
    recommend([rng,] input, questions...; schedule=nothing, strategy=:auto, ...)
    recommend([rng,] input; questions=(), pilot_draws=(), pilot=(;), ...)

Propose a sweep and estimators for a model, observations or a configured
[`MCMC`](@ref) fit. For a model supply the same evidence and priors as for
`MCMC(model; ...)`. Display the plan to see what will run. Inspect
`plan.schedule`, `plan.assessment.capabilities` and `plan.assessment.outbreak`.
The choices use the declared model and observations. Optional separate
`pilot_draws`, `household` and `covariate_contrasts` go to [`outbreak_profile`](@ref).

The default attempts paths for half the hidden roster per sweep, rounded up
and capped at 16 attempts, selecting with replacement. If pilot histories
show more than ten parent options per acquisition on the median draw, a
genetic graph fit tries up to four alternatives with a proposal correction.
Override these costs with `path_attempts` and `source_proposals`. For one-pass
models see [`sampling_plan`](@ref) for the date and risk options. Pass a
[`Schedule`](@ref) for complete control of the moves.

No chains run by default. With a started fit, supply settings such as
`pilot=(sampler=(warmup=64,sweeps=128), transmission=(sweeps=128,))`.
The optional pilots run on private copies, in the order [`tune_sampler`](@ref),
[`tune_transmission`](@ref), [`tune_tempering`](@ref). Each receives its own
named tuple of keywords. Read the corresponding tables in `plan.assessment`.
A sampler comparison needs at least one question. A transmission pilot
requires retained links and a tempering pilot requires genetic evidence.
A short pilot can miss whole explanations of an outbreak.
"""
function recommend(rng::AbstractRNG,input::_Study,qs...;questions=nothing,kwargs...)
  fit,options = _setup(input;kwargs...)
  return _recommend(rng,fit,_requests(qs,questions);options...)
end
recommend(input::_Study,qs...;kwargs...) = recommend(_default_rng(),input,qs...;kwargs...)
