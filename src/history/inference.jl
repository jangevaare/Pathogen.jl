# Each adaptive block has private moments and an absolute sweep counter.
# A block is identified by its position, ordered parameters and initial scale.
mutable struct _ParameterTuning
  names::Tuple
  initial::Matrix{Float64}
  moments::RunningCovariance
  covariance::Matrix{Float64}
end

const _ParameterBlocks = Dict{Int,_ParameterTuning}


_model_only(fit::MCMC{DiseaseGraph}) = fit.problem

function Base.show(io::IO, fit::MCMC{DiseaseGraph})
  print(io, fit.problem.model, ", ", length(fit.markov_chains), " history chains")
end

function _parameters_from_vector(p, priors, x)
  length(x) == length(priors) || throw(DimensionMismatch("Expected a value per prior"))
  return merge(p, NamedTuple{keys(priors)}(Tuple(Float64.(x))))
end
_parameter_vector(p, priors) = Float64[getproperty(p, k) for k in keys(priors)]

"""
    MCMC(model::EpidemicModel, [law, data]; parameters=NamedTuple(),
         priors=NamedTuple(), fixed_paths=nothing, nmax=typemax(Int),
         constraints=EventWindow[], substitution_parameters=(), samples=nothing)
    MCMC(observations::HistoryObservations; kwargs...)

Fit a complete roster over fixed follow-up. For PhyloILM, supply dated
sequences with `samples=records` unless the model already includes them.
The scientific assumptions are in `fit.model`. Observations, sequence
samples and hard constraints are available in `fit.evidence`.

Supply `fixed_paths=Dict(person => events)` for each person whose complete
path is known. An empty event list means the person remained in their
entry state throughout follow-up. The remaining paths can change. Observation data never implicitly fix a person's infection status.
An optional finite `nmax` restricts the target to at most that many jumps
per hidden person. Exceeding it rejects a proposal. Fixed paths are exempt.
Use `constraints` for [`EventWindow`](@ref) bounds or exact dates on just
part of a person's path. Under `conditioning=:first_event` supply a complete
history to `start!`. Only the times of its given transitions can change.
Use fixed follow-up to infer whether an episode occurred.

`parameters` contains fixed values and starting values. A named independent
prior in `priors` makes that scalar parameter uncertain. If a starting
value is omitted, the prior median provides a deterministic starting
point. Guided starts can disperse the chains with independent prior draws. Rate and
observation callbacks both receive the parameter named tuple. Starting
values are never copied from a simulation by `MCMC(observations)`.
In a PhyloILM, list the prior names for the substitution parameters in
`substitution_parameters` to enable `split_parameters=true` during sampling.
"""
function MCMC(m::EpidemicModel{M}, law, data;
              parameters::NamedTuple=NamedTuple(), priors::NamedTuple=NamedTuple(),
              hidden=eachindex(m.initial), fixed_paths=nothing, nmax::Integer=typemax(Int),
              constraints=EventWindow[], substitution_parameters=(), samples=nothing) where M
  law === nothing && data !== nothing && throw(ArgumentError("Missing observation law"))
  for (channel,records) in _observations(law,data)
    channel isa Union{DelayedReports,VisitSchedule} && records === nothing &&
      throw(ArgumentError("Supply observation records. Use an empty list of reports for observed silence."))
  end
  people, fixed = _fixed_paths(m, hidden, fixed_paths)
  allunique(people) && all(i -> 1 <= i <= length(m.initial), people) ||
    throw(ArgumentError("Hidden individuals must be distinct roster indices"))
  nmax >= 0 || throw(ArgumentError("nmax must be nonnegative"))
  for (key, prior) in pairs(priors)
    prior isa UnivariateDistribution ||
      throw(ArgumentError("Expected a univariate prior for $key"))
    if !haskey(parameters, key)
      centre = try
        quantile(prior, 0.5)
      catch err
        err isa MethodError || rethrow()
        throw(ArgumentError("Supply a starting value for $key because its prior has no median method"))
      end
      isfinite(centre) && insupport(prior, centre) ||
        throw(ArgumentError("Supply a finite starting value within the prior support for $key"))
      parameters = merge(parameters, NamedTuple{(key,)}((centre,)))
    end
  end
  p = _parameters_from_vector(parameters, priors, _parameter_vector(parameters, priors))
  m = _bind_samples(m,samples)
  alignment = M === PhyloILM ? m.genetics.alignment : nothing
  M === PhyloILM && alignment === nothing &&
    throw(ArgumentError("A genetic fit needs at least one sequence"))
  block = Tuple(substitution_parameters)
  if !isempty(block)
    M === PhyloILM || throw(ArgumentError("Substitution parameters require a PhyloILM"))
    allunique(block) && all(k -> k isa Symbol && haskey(priors, k), block) ||
      throw(ArgumentError("Specify distinct substitution parameters with priors"))
  end
  evidence = Evidence(data, people, _constraints(m, constraints), alignment, fixed)
  _check_fixed_support(evidence)
  model = _model_with(_with_alignment(m,nothing);observations=law)
  problem = InferenceProblem(model, priors, evidence, p, Int(nmax),
                             block, _observation_index(law, data), GeneticTarget())
  return _graph_fit(problem)
end

function _graph_fit(problem::InferenceProblem{<:EpidemicModel{M}}) where M
  p = problem.parameters
  links = M === ILM ? Nothing : Vector{Transmission}
  chain = MarkovChain{DiseaseGraph,M,HistoryDraw{typeof(p),links,History},_ParameterBlocks}
  return _fit(DiseaseGraph, M, problem, chain)
end
MCMC(m::EpidemicModel, law=m.observations; data=nothing, kwargs...) =
  MCMC(m, law, data; kwargs...)
MCMC(obs::HistoryObservations; kwargs...) = MCMC(obs.model, obs.law, obs.data; kwargs...)

function _within_limit(problem, h)
  length(h) <= problem.nmax && return true
  return all(i -> h.offsets[i+1] - h.offsets[i] <= problem.nmax, problem.hidden)
end

# First-event conditioning omits the waiting law of the first jump. It is
# defined for an observed set of jumps, not for comparing event counts.
function _same_marks(a, b)
  a.offsets == b.offsets || return false
  for k in eachindex(a.order)
    a.events[a.order[k]].transition == b.events[b.order[k]].transition || return false
  end
  return true
end

# The first supported start defines the data for people with known paths.
# Ignore arbitrary editing IDs when checking a dispersed start or a replay.
function _same_fixed_paths(fit, h)
  problem = fit.problem
  _matches_fixed(problem,h) || return false
  isempty(fit.markov_chains) && return true
  reference = first(first(fit.markov_chains).draws).history
  return _matches_template(problem,reference,h)
end

function _matches_template(problem, reference, h)
  problem.model.conditioning === :first_event && !_same_marks(reference,h) && return false
  length(problem.hidden) == length(problem.model.initial) && return true
  hidden = Set(problem.hidden)
  fixed(path) = [(e.individual, e.transition, e.time) for e in path if !(e.individual in hidden)]
  return fixed(reference) == fixed(h)
end

function _allowed_path(problem, h)
  return h !== nothing && _within_limit(problem, h) && _matches_fixed(problem,h) &&
         _satisfies(h, problem.constraints)
end

_supported(problem, h, p, score) = isfinite(_marginal(score)) && _has_support(problem.model, h, p)

function _candidate(work, problem, h, p; previous=nothing)
  _allowed_path(problem, h) || return nothing
  score = _score!(work, problem.model, h, p, problem.law, problem.data, problem.priors;
                  incremental=true, previous=previous)
  return _supported(problem, h, p, score) ? score : nothing
end

_snapshot(draw) = HistoryDraw(copy(draw.history), deepcopy(draw.parameters),
  draw.sources === nothing ? nothing : copy(draw.sources), draw.score)

function _start_parameters(rng, problem, overrides, disperse)
  p, priors = problem.parameters, problem.priors
  if overrides !== nothing
    all(k -> haskey(priors, k), keys(overrides)) ||
      throw(ArgumentError("Only parameters with priors can vary between starts"))
    p = _parameters_from_vector(p, priors, _parameter_vector(merge(p, overrides), priors))
  elseif disperse && !isempty(priors)
    p = _parameters_from_vector(p, priors, [rand(rng, prior) for prior in values(priors)])
  end
  if !isfinite(_parameter_prior(problem.model, p, priors))
    disperse && return nothing
    throw(ArgumentError("Invalid initial parameters. Check prior support and nonnegative rate variables."))
  end
  return p
end

# Revisit every event, observation, parent and sequence from the initial
# conditions, without using any proposal workspace. For large static data
# an event table avoids scanning the entire pair matrix after every jump.
# Check callbacks with the unmodified, direct evaluation even if declared.
_checked_incremental(m,h) = length(m.initial) >= 128 && length(h.events) >= 64 &&
                              all(r -> _declared_feature(r,false),values(m.rates))
function _fresh_history_score(problem,draw)
  m, h = problem.model, draw.history
  table = _checked_incremental(m,h)
  return replay(m,h,draw.parameters; sources=draw.sources,law=problem.law,
                data=problem.data,priors=problem.priors,incremental=table)
end

function _start_history(rng, problem::InferenceProblem{<:EpidemicModel{M}}, history, parameters, attempts, initializer, sources; search=false) where M
  m = problem.model
  work = LikelihoodWorkspace(m)
  cases = history === nothing && _has_case_roster(problem)
  if !cases && history === nothing && problem.evidence.fixed_paths !== nothing
    history = problem.evidence.fixed_paths
    if !isempty(problem.hidden) && !(initializer isa GuidedStart)
      initializer = GuidedStart()
    end
  end
  guided = initializer isa GuidedStart
  if !cases && m.conditioning === :first_event && (guided || history === nothing)
    throw(ArgumentError("First-event conditioning needs a supplied history with fixed events. Use fixed follow-up to sample event counts."))
  end
  guided || initializer === :simulation ||
    throw(ArgumentError("Choose GuidedStart() or :simulation as the initializer"))
  if history === nothing
    cases || length(problem.hidden) == length(m.initial) ||
      throw(ArgumentError("Specify the fixed paths in a starting history"))
  else
    _check_history(m, history)
  end
  if sources !== nothing
    !(m isa EpidemicModel{ILM}) && sources isa AbstractVector{Transmission} ||
      throw(ArgumentError("Starting links require TNILM or PhyloILM and a vector of transmissions"))
    history !== nothing && !guided ||
      throw(ArgumentError("Supply a complete history alongside starting links"))
  end
  disperse = (guided ? initializer.disperse : search && history === nothing) &&
             parameters === nothing && !isempty(problem.priors)
  conflict = "No supported starting history found"
  for attempt in 1:attempts
    p = _start_parameters(rng, problem, parameters, disperse)
    if p === nothing
      conflict = "A prior draw fell outside the rate model's support"
      continue
    end
    if cases
      h = _case_start(rng,problem)
      h === nothing && continue
    elseif guided
      try
        h = _guided_start(rng, problem, p, history, initializer, disperse)
      catch err
        err isa StartExhausted || rethrow()
        conflict = err.reason
        continue
      end
    elseif history === nothing
      h = _propagate(rng, work, m, p, problem.nmax; fitting=true)
    else
      h = copy(history)
    end
    score = _candidate(work, problem, h, p)
    if score === nothing
      guided && (conflict = "The assembled paths conflict with the observations or source constraints")
      history !== nothing && !guided && break
      continue
    end
    if sources === nothing
      draw = m isa EpidemicModel{PhyloILM} ? _propose_sources(rng, m, h, p, score) :
                                           _restore_sources(rng, m, h, p, score)
    else
      z = collect(Transmission, sources)
      draw = HistoryDraw(h, p, z, _joint_score(m, h, p, z, score))
    end
    if !isfinite(sum(draw.score))
      sources === nothing || throw(ArgumentError("Initial links or dated samples are incompatible"))
      conflict = "Dates, samples or parents have zero joint support"
      continue
    end
    if guided && !cases
      for pass in 1:initializer.refinement, i in shuffle(rng, problem.hidden)
        draw = apply_move(rng, ConditionalPath(i; max_grid=initializer.max_grid), problem, draw, work)
      end
    end
    # Always validate the start independently of any proposal scratch.
    check = _fresh_history_score(problem,draw)
    isfinite(sum(check)) || error("Initialization returned an unsupported state")
    state = HistoryDraw(draw.history, p, draw.sources, check)
    return _chain(DiseaseGraph, M, state, rng, _ParameterBlocks(); analysis_id=problem.analysis_id)
  end
  (guided || cases || search) && throw(StartExhausted("Search stopped after $attempts attempts. $conflict"))
  throw(ArgumentError("$conflict. Supply a feasible history or choose GuidedStart()"))
end

"""
    start!([rng,] fit, chains=1; history=nothing, parameters=nothing,
           attempts=1000, distributed=false, initializer=:auto, sources=nothing)

Start independent chains. Supply a supported history and optionally
its transmission links, or use forward simulation. With no history,
`:auto` selects guided initialization if a hidden event is pinned to
an exact date and forward simulation otherwise. For strong evidence,
`initializer=GuidedStart()` constructs hidden paths from observations.
With guided starts a supplied history specifies only the non-hidden paths.
Fixed paths must agree across starts. The first row is initialization.
"""
function start!(rng::AbstractRNG, fit::MCMC{DiseaseGraph}, chains::Integer=1;
                history=nothing, parameters=nothing, attempts::Integer=1000,
                distributed::Bool=false, initializer=:auto, sources=nothing)
  chains > 0 && attempts > 0 || throw(ArgumentError("chains and attempts must be positive"))
  problem = _model_only(fit)
  if history !== nothing
    _same_fixed_paths(fit, history) ||
      throw(ArgumentError("Fixed paths differ from the first start. Use a separate fit for different data"))
  end
  if initializer === :auto
    initializer = history === nothing && _hidden_pins(problem) ? GuidedStart() : :simulation
  end
  seeds = rand(rng, UInt64, chains)
  initialize_one(seed) = _start_history(MersenneTwister(seed), problem, history, parameters,
                                         attempts, initializer, sources)
  results = _chain_jobs(seeds, distributed, false, 1, "Initialization progress") do seed, channel
    initialize_one(seed)
  end
  append!(fit.markov_chains, results)
  return fit
end
start!(fit::MCMC{DiseaseGraph}, args...; kwargs...) = start!(_default_rng(), fit, args...; kwargs...)

_move_name(move) = string(nameof(typeof(move)))
_move_name(move::WithSources) = "WithSources(" * _move_name(move.move) * ")"
function _move_name(move::UpdateParameters)
  prefix = move.update === nothing ? "UpdateParameters" : "risk_update"
  return move.block === nothing ? prefix : prefix * "(" * join(move.block, ", ") * ")"
end

function _prepare_move(mc, problem, move, index)
  label = string(index, " ", _move_name(move))
  kind = _move_kind(move, problem)
  stats = get!(() -> _MoveStats(kind), mc.stats, label)
  if move isa UpdateParameters
    priors = _block_priors(move, problem.priors)
    if move.covariance !== nothing && !isempty(priors)
      initial = _block_covariance(move, priors)
      names = keys(priors)
      block = get(mc.tuning, index, nothing)
      if block === nothing || block.names != names || block.initial != initial
        block = _ParameterTuning(names, copy(initial), RunningCovariance(length(names)), copy(initial))
        mc.tuning[index] = block
      end
      return (move=move, stats=stats, block=block)
    end
  end
  return (move=move, stats=stats, block=nothing)
end

function _adapt_block!(block, draw, refresh, regularization)
  block === nothing && return
  x = Float64[getproperty(draw.parameters, k) for k in block.names]
  _record_parameters!(block.moments, x)
  if refresh
    block.covariance = _adapted_covariance(block.moments, block.initial,
                                           block.covariance, regularization)
  end
end

function _state_changed(a, b)
  a === b && return false
  isequal(a.parameters, b.parameters) || return true
  same_ids = true
  if a.history !== b.history
    length(a.history) == length(b.history) || return true
    for (x, y) in zip(a.history, b.history)
      x.transition == y.transition && x.individual == y.individual && x.time == y.time || return true
      same_ids &= x.id == y.id
    end
  end
  return _sources_changed(a,b,same_ids)
end

# Once the order of the same events is established, compare origins by
# person and episode. A change in storage order or editing ID alone does
# not supply a new source assignment or a different starting point.
function _sources_changed(a,b,same_ids)
  left, right = a.sources, b.sources
  (left === nothing || right === nothing) && return left !== right
  if same_ids
    return left != right && !issetequal(left, right)
  end
  ids = Dict(x.id => y.id for (x,y) in zip(a.history, b.history))
  ids[0] = 0
  rename(e) = e === nothing ? nothing : EpisodeID(e.individual, ids[e.id])
  return !issetequal((Transmission(rename(t.child), rename(t.source)) for t in left), right)
end

function _apply_step(rng, step, problem, old, work, interval)
  move, block = step.move, step.block
  if block !== nothing
    covariance = interval == 0 ? block.initial : block.covariance
    move = UpdateParameters(nothing, move.block, covariance)
  end
  work.outcome = :pending
  t = time_ns()
  state = apply_move(rng, move, problem, old, work)
  _count_move!(step.stats, work.outcome, _state_changed(old, state), t)
  return state
end

# Only an automatically chosen block can use this fallback. The history
# is held fixed by both kernels. Decide from its size before any proposal,
# never from a trial rate, parent, acceptance decision or failed computation.
function _history_step(mc, problem, step, index, history, limit)
  if length(history) > limit && step.move isa Union{RateGibbs,RateScale}
    return _prepare_move(mc,problem,UpdateParameters(;block=step.move.block),index)
  end
  return step
end

function _history_sweeps!(rng, mc, original, n, moves, save_every, interval, until,
                          regularization, progress=false, channel=nothing, monitor=nothing,
                          automatic=false, path_attempts=1)
  _check_continuation(mc,original)
  # The refresh interval and regularization determine the next proposal
  # just as much as the running moments do. Preserve all three settings
  # when a chain pauses partway through warmup or moves to another worker.
  mc.adaptation_until = until
  mc.adaptation_interval = interval
  mc.adaptation_regularization = regularization
  caches = _FeatureCaches(IdDict(),Ref{Any}(mc.current.parameters))
  problem = _with_rate_cache(original,caches)
  accepted_parameters = any(r -> r.f.cache isa _ProposalFeatureCache,values(caches.rates)) ?
                        caches.accepted : nothing
  work = LikelihoodWorkspace(problem.model)
  steps = map(enumerate(moves)) do pair
    _prepare_move(mc, problem, last(pair), first(pair))
  end
  limit = automatic && any(x -> x isa Union{RateGibbs,RateScale},moves) ?
          _profile_capacity(_rate_basis(problem.model)) : typemax(Int)
  function transition()
    state = mc.current
    for (i,proposal) in enumerate(steps)
      step = _history_step(mc,problem,proposal,i,state.history,limit)
      # Keep one proposal slot, tuning index and diagnostic counter even
      # for a large roster. Each draw conditions on the last complete state.
      move = step.move
      random_path = _random_path(move)
      for _ in 1:(random_path ? path_attempts : 1)
        state = _apply_step(rng, step, problem, state, work, interval)
        accepted_parameters === nothing || (accepted_parameters[] = state.parameters)
      end
    end
    # Limit rounding drift from local differences. Use the absolute sweep
    # so splitting a run never changes its numerical path. On a fully
    # observed history parameter updates use absolute scores throughout.
    if (mc.iterations + 1) % 256 == 0 && !isempty(problem.hidden) && _has_local_rates(problem.model)
      work.profile = nothing
      score = _fresh_history_score(original,state)
      isfinite(sum(score)) || error("The current history has no support under full replay")
      state = HistoryDraw(state.history, state.parameters, state.sources, score)
    end
    monitor === nothing || monitor(state)
    return state
  end
  function adapt(refresh)
    for step in steps
      _adapt_block!(step.block, mc.current, refresh, regularization)
    end
  end
  return _sweeps!(transition, adapt, mc, n, save_every, interval, until, progress, channel)
end

function _default_moves(problem, risk_update, split_parameters)
  # An unconstrained forward simulation would miss an exact date
  # with probability one, leaving even the person's free dates fixed.
  model = problem.model
  steps = if isempty(problem.hidden)
    ()
  elseif model.conditioning === :first_event || _has_case_roster(problem)
    width = (model.window[2] - model.window[1]) / 20
    (ShiftEventTime(max(width, nextfloat(0.0))),)
  elseif _hidden_pins(problem)
    (ConditionalPath(),)
  else
    (ResamplePath(),)
  end
  if split_parameters
    problem.model isa EpidemicModel{PhyloILM} ||
      throw(ArgumentError("split_parameters requires PhyloILM"))
    substitution = problem.substitution_parameters
    isempty(substitution) &&
      throw(ArgumentError("Specify the substitution_parameters in MCMC, or provide explicit blocks"))
    risk = Tuple(k for k in keys(problem.priors) if !(k in substitution))
    steps = (steps..., UpdateParameters(; block=substitution))
    if !isempty(risk)
      steps = (steps..., UpdateParameters(risk_update; block=risk))
    elseif risk_update !== nothing
      throw(ArgumentError("No remaining parameters for risk_update"))
    end
  elseif !isempty(problem.priors)
    steps = (steps..., UpdateParameters(risk_update))
  elseif risk_update !== nothing
    throw(ArgumentError("A parameter transition needs at least one prior"))
  end
  # In a fixed-window TN fit either path or parameter updates restore
  # all links. If both are fixed, only the source draw is needed.
  redraw = model isa EpidemicModel{PhyloILM} ||
           (model isa EpidemicModel{TNILM} && (isempty(steps) || model.conditioning === :first_event ||
                                                _has_case_roster(problem)))
  return redraw ? (steps..., ResampleSources()) : steps
end

function _iterate_history!(rng, fit, n; moves=nothing, risk_update=nothing,
                           split_parameters::Bool=false,kwargs...)
  moves !== nothing && (risk_update !== nothing || split_parameters) &&
    throw(ArgumentError("Use explicit UpdateParameters moves or the default schedule options"))
  steps = moves === nothing ? _default_moves(fit.problem,risk_update,split_parameters) : Tuple(moves)
  s = Schedule{typeof(steps)}(steps,Int(any(_random_path,steps)),false,false)
  return _run_scheduled!(rng,fit,n,s;kwargs...)
end

"""
    iterate!([rng,] fit::MCMC, n; moves=nothing,
             risk_update=nothing, distributed=false, progress=false, save_every=1,
             split_parameters=false, adapt_cov=100, adapt_until=0, regularization=1e-6)

Run `n` complete sweeps of each chain. Retain initialization and every
`save_every`th completed sweep. Zero saves no additional draws. The
current state always advances, including on a distributed worker. Each move returns a
complete state. The default schedule omits path proposals when
`hidden` is empty. Otherwise it uses [`ResamplePath`](@ref), or
[`ConditionalPath`](@ref) if any hidden path has an exact event date.
First-event conditioning keeps the event set fixed and uses
[`ShiftEventTime`](@ref) with a standard deviation of 5% of the window.
The default parameter proposal draws from the priors.
A supplied `risk_update(rng, logdensity, current)` replaces that transition.
Its vector follows prior order and integrates out sources when possible.
With genetic evidence it holds the links fixed. With `split_parameters=true`
update the declared substitution parameters first and pass the remaining
parameters to the risk update. Alternatively supply `moves` with explicit
parameter blocks. Gaussian blocks learn a separate covariance in each
chain when `adapt_until` is positive. Adapt at multiples of `adapt_cov`
and the cutoff, counted in completed sweeps. Set `adapt_cov=0` for the
initial covariance throughout. The defaults above apply to a new chain.
On continuation, omitted warmup settings keep the previous cutoff,
refresh interval and regularization. Supply a value to change that
setting from the next sweep onward. See [`move_diagnostics`](@ref).

For one serial chain an explicit RNG drives the sweeps. Otherwise each
chain continues its own stream from initialization, independent of worker
placement. Load Pathogen and any named callbacks on all workers.
"""
iterate!(rng::AbstractRNG, fit::MCMC{DiseaseGraph}, n::Integer; kwargs...) =
  _iterate_history!(rng, fit, n; kwargs...)
iterate!(fit::MCMC{DiseaseGraph}, n::Integer; kwargs...) = _iterate_history!(nothing, fit, n; kwargs...)
