# A scientific model may already have been bound to records. Split off
# fitting inputs once, before making any computational decisions.
const _Study = Union{MCMC,EpidemicModel,HistoryObservations,InferenceProblem}

_setup(problem::InferenceProblem; kwargs...) = (problem, (;kwargs...))

_setup(fit::MCMC;kwargs...) = (fit,(;kwargs...))
function _setup(records::HistoryObservations;kwargs...)
  haskey(kwargs,:data) && throw(ArgumentError("The observations already supply the data"))
  return _setup(records.model;data=records.data,kwargs...)
end
function _setup(model::EpidemicModel; data=nothing,samples=nothing,parameters=NamedTuple(),
                priors=NamedTuple(),substitution_parameters=(),event_roster=nothing,
                constraints=EventWindow[],fixed_paths=nothing,nmax=typemax(Int),kwargs...)
  problem = InferenceProblem(model;data=data,samples=samples,parameters=parameters,priors=priors,
             substitution_parameters=substitution_parameters,event_roster=event_roster,
             constraints=constraints,fixed_paths=fixed_paths,nmax=nmax)
  return problem,(;kwargs...)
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
function _planning_notes(cap,profile,plan,sweeps=0)
  obs = profile.observed
  notes = String[]
  # Only the returned plan can tell us how many random moves there are
  # and which attempt count survived the comparison.
  n = cap.hidden_people
  _,untouched = _path_coverage(n,plan,1)
  if !ismissing(untouched)
    k = plan.path_attempts
    count = k == 1 ? "one attempt" : "$k attempts"
    percent = round(Int,100*(1-untouched))
    reach = n == 1 ? "The only hidden person is selected every sweep." :
            "Expect to reach about $percent% of the $n hidden people per sweep before checking feasibility or acceptance."
    push!(notes,"Each random path move makes $count. $reach")
    n > 32 && k == 16 && push!(notes,"The default caps each random path move at 16 attempts.")
    if sweeps > 0
      _,fraction = _path_coverage(n,plan,sweeps)
      if fraction >= 0.05
        push!(notes,"Expect about $(round(Int,100*fraction))% of hidden people per chain to receive no random path attempt in $sweeps measured sweeps. Try more sweeps.")
      end
    end
  end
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
  if any(m -> m isa CaseTimeSweep || _sir_step(m),plan.moves)
    push!(notes,"The dense pair table for date updates uses $(_date_table_bytes(plan.problem)) bytes per active chain.")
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
  all(isnothing,(event_batches,link_rate,reversals)) ||
      throw(ArgumentError("Use Schedule to select an explicit date or source update"))
  requested = path_attempts === nothing ? rec.path_attempts : path_attempts
  parents = source_proposals === nothing ? rec.source_proposals : source_proposals
  plan = sampling_plan(fit,qs...;strategy=strategy,risk_update=risk_update,max_grid=max_grid,
                         path_attempts=requested,source_proposals=parents)
  return plan,rec.notes
end

function _recommend(rng,study,qs; schedule=nothing,strategy::Symbol=:auto,
                    max_grid::Integer=100000,risk_update=nothing,path_attempts=nothing,
                    event_batches=nothing,link_rate=nothing,reversals=nothing,
                    source_proposals=nothing,pilot_draws=(),household=nothing,
                    covariate_contrasts=NamedTuple(),pilot=nothing,chains=nothing,starts=nothing,
                    history=nothing,initialization=NamedTuple(),_clock=_monotonic_seconds,
                    _entered=_clock(),_cost=nothing)
  problem = study isa MCMC ? study.problem : study
  options = _start_options(problem,history,max_grid,initialization)
  existing = study isa MCMC ? study.markov_chains : ()
  if !isempty(existing)
    starts === nothing || throw(ArgumentError("A started fit already supplies initial states"))
    starts = [chain.current.state for chain in existing]
  end
  if starts !== nothing
    starts isa Union{Tuple,AbstractVector} && all(s -> s isa EpidemicState,starts) ||
      throw(ArgumentError("Give one complete EpidemicState per chain in starts"))
    history === nothing && isempty(initialization) ||
      throw(ArgumentError("Use either complete starting states or initialization settings"))
    chains === nothing || chains == length(starts) ||
      throw(ArgumentError("Supply one starting state per chain"))
    chains = length(starts)
  end
  chains === nothing || (chains = _check_count(:chains,chains,1))
  static = pilot === nothing || (pilot isa NamedTuple && isempty(pilot))
  static && starts !== nothing && isempty(existing) &&
    throw(ArgumentError("Use pilot=(refine=0, sweeps=0) to check supplied starts"))
  if source_proposals !== nothing
    source_proposals isa Integer && !(source_proposals isa Bool) &&
      0 <= source_proposals < typemax(Int) || throw(ArgumentError("Use a nonnegative source proposal count"))
  end
  cap = model_capabilities(problem;max_grid=max_grid)
  profile = outbreak_profile(problem;pilot_draws=pilot_draws,household=household,
                             covariate_contrasts=covariate_contrasts)
  plan, notes = _preliminary(problem,qs,cap,profile,schedule,strategy,max_grid,risk_update,
                             path_attempts,event_batches,source_proposals,link_rate,reversals)
  _check_coverage(problem,plan)
  assessment = (status=:static, capabilities=cap, outbreak=profile, sampler=nothing,
                transmission=nothing, tempering=nothing, rounds=0)
  if static
    return SamplingPlan(plan.problem,plan.strategy,plan.schedule,plan.questions,plan.estimators,
                        unique([plan.notes;notes;_planning_notes(cap,profile,plan)]),assessment,nothing,chains)
  end
  pilot isa NamedTuple || throw(ArgumentError("Supply pilot settings as a named tuple"))
  if haskey(initialization,:attempts)
    get(pilot,:attempts,options.attempts) == options.attempts ||
      throw(ArgumentError("Specify the same attempts limit for initialization and the pilot"))
    pilot = merge(pilot,(attempts=options.attempts,))
  end
  limits = _pilot_limits(pilot,starts !== nothing || history !== nothing)
  budget = _PilotBudget(_clock,Float64(_entered),limits.seconds)
  fit = study isa MCMC ? study : MCMC(problem)
  explicit = schedule !== nothing || strategy !== :auto
  candidates, skipped = _comparison_plans(fit,plan,pilot,limits,explicit,max_grid,risk_update)
  scales = _comparison_scales(fit,plan.questions,pilot)
  stages = _pilot_stages(fit,plan,pilot,limits)
  count = something(chains,4)
  prepared, search = _prepare_starts(rng,fit,count,budget,limits,starts,history,options)
  start_seconds = _elapsed(budget)
  refined = _refine_starts!(prepared,plan,limits,budget)
  duplicates = _duplicate_starts(prepared)
  diagnostics = merge(search,(refined=refined, duplicates=duplicates,
                               supplied=starts !== nothing, seconds=start_seconds))
  if !isempty(duplicates)
    push!(notes,"Some starting states coincide or are very close. Inspect assessment.starts.duplicates and check whether the records force agreement.")
  end
  states = [deepcopy(chain.current.state) for chain in prepared.markov_chains]
  status = isempty(candidates) ? :starts_only : :inconclusive
  sampler = nothing
  original = plan.schedule
  if !isempty(candidates) && !_expired(budget)
    plan,sampler = _compare_schedules(rng,prepared,plan,candidates,skipped,limits,scales,budget,_cost)
    if sampler.ranked
      status = :ranked
      push!(notes,"Compared complete rounds on private chains. Check agreement and precision on independent production draws.")
    elseif sampler.assessed
      status = :assessed
      push!(notes,"Only one distinct schedule was measured. Check its precision in production.")
    end
  end
  if sampler !== nothing && !isempty(sampler.comparisons)
    for row in eachrow(sampler.comparisons)
      isfinite(row.loss) && continue
      reason = if row.trace === :conflict
        "the chains disagree on the answer or how often it is defined"
      elseif row.trace === :absent
        "no sampled outbreak had the required episodes"
      elseif row.trace === :flat
        "at least one chain never changed its answer"
      else
        "the pilot could not estimate the error in the answer or its occurrence probability"
      end
      push!(notes,"Candidate $(row.candidate) could not be ranked for $(row.question) because $reason.")
    end
  end
  if status === :inconclusive
    reason = sampler === nothing || sampler.rounds < 2 * limits.batches ?
             "The time limit left too few complete rounds." :
             "Too few schedules gave usable error estimates for all questions."
    choice = isequal(plan.schedule,original) ? "original" : "first compatible"
    push!(notes,"$reason Keeping the $choice schedule and its estimators.")
  end
  transmission,tempering = _optional_pilots!(notes,rng,prepared,plan,stages,budget)
  _check_coverage(prepared,plan)
  elapsed = _elapsed(budget)
  rounds = sampler === nothing ? 0 : sampler.rounds
  environment = (julia=VERSION, pathogen=pkgversion(@__MODULE__), threads=Threads.nthreads(),
                 architecture=Sys.ARCH, cpu=Sys.CPU_NAME)
  report = merge(assessment,(;status,starts=diagnostics,limits,elapsed,rounds,sampler,transmission,
                 environment,analysis_id=problem.analysis_id,
                 tempering,overrun=max(0.,elapsed-limits.seconds),scales,
                 covariance=plan.frozen && status === :ranked ? :pilot : :schedule))
  return SamplingPlan(plan.problem,plan.strategy,plan.schedule,plan.questions,plan.estimators,
                      unique([plan.notes;notes;_planning_notes(cap,profile,plan,rounds)]),report,states,count)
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
Override these costs with `path_attempts` and `source_proposals`. Pass a
[`Schedule`](@ref) for complete control of the moves.

No chains run by default and inspecting the rules consumes no random
numbers. For an unstarted problem, `pilot=(refine=4, sweeps=0)` prepares
and checks starting states only. To compare eligible strategies, use
`pilot=(refine=4, warmup=64, sweeps=128, batches=8)`. Add `seconds=30`
for one shared soft deadline. These counts are also the defaults for
a time-only pilot. A callback or compilation can run past the deadline.
A single eligible schedule can be assessed (`:assessed`) and estimators
compared without choosing a winning schedule. A ranking (`:ranked`) needs
usable errors from at least two distinct schedules. Inconclusive trials
keep the original schedule and estimators when that schedule is in the
comparison and eligible. Otherwise they use the first compatible schedule.

For a fixed amount of work, `pilot=(threaded=true,)` runs candidate
schedules concurrently during warmup and measurement. Callbacks must be
thread-safe and shared data read-only. Starts, preparation and ranking
remain serial. A time limit, a single schedule or a single Julia compute
thread keeps the comparison serial. Inspect `sampler.threaded` for the
mode used. The same seeds give each schedule the same streams. Timings
and the resulting choice can vary. Production threading is independent.

After all chains have a valid starting state, the planner can try one more
state for each generated start after the first. It keeps the more distinct
one, comparing events, parents, dates and parameter values. Set
`alternatives=0` inside `pilot` to skip this check. Both searches share the
per-chain limit `attempts`. Supplied starts never enter this search and
are only refined on explicit request.
Inspect `plan.assessment.status`, `elapsed`, `overrun`, `starts` and
`sampler.comparisons`. A short pilot cannot establish convergence.

When a comparison runs, `sampler.effort` gives the actual sweeps for each
chain and the number included in the ranking. In `sampler.traces`, each
matrix has a row per complete round and a column per chain. A missing
answer stays on the original sweep clock. The first question that uses
a shared calculation carries its elapsed time.

If a question asks for an unknown input to a rate coefficient, the
default pilot tries two and six [`RateAllocation`](@ref) passes where
eligible. Supply `pilot.sampler.strategies` to compare date strategies at
their static pass counts. Use `schedule_id` to match timings, moves and
traces to `sampler.seeds`. Estimator choices can share those draws.

Each schedule uses independent streams from the same complete starting
states. Only complete rounds contribute to the ranking. The loss is
elapsed time times the largest squared Monte Carlo error scaled by the
question's units. Occurrence errors enter separately. Supply `scales`
in question order to change these units. Explicit schedules keep their
moves. Request additional diagnostics with nested `transmission` and
`tempering` settings. A new combination of moves requires a separate
comparison before use. See also [`tune_sampler`](@ref).
"""
function recommend(rng::AbstractRNG,input::_Study,qs...;questions=nothing,
                   _clock=_monotonic_seconds,kwargs...)
  entered = _clock()
  fit,options = _setup(input;kwargs...)
  return _recommend(rng,fit,_requests(qs,questions);_clock=_clock,_entered=entered,options...)
end
recommend(input::_Study,qs...;kwargs...) = recommend(_default_rng(),input,qs...;kwargs...)
