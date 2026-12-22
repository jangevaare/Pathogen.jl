# The problem travels to a worker without the other chains' saved histories.
struct InferenceProblem{M,L,D,P,R,B,I}
  model::M
  law::L
  data::D
  parameters::P
  priors::R
  hidden::Vector{Int}
  nmax::Int
  constraints::Vector{EventWindow}
  substitution_parameters::B
  observation_index::I
  target::GeneticTarget
end

function InferenceProblem(m, law, data, parameters, priors, hidden, nmax, constraints, block, index)
  return InferenceProblem(m, law, data, parameters, priors, hidden, nmax, constraints, block,
                          index, GeneticTarget())
end

logtarget(problem::InferenceProblem, score::HistoryScore) = logtarget(problem.target, score)

function _with_target(problem::InferenceProblem, target::GeneticTarget)
  target === problem.target && return problem
  problem.model isa EpidemicModel{PhyloILM} ||
    throw(ArgumentError("A powered sequence likelihood requires a PhyloILM"))
  return InferenceProblem(problem.model, problem.law, problem.data, problem.parameters,
                          problem.priors, problem.hidden, problem.nmax, problem.constraints,
                          problem.substitution_parameters, problem.observation_index, target)
end

# Each adaptive block has private moments and an absolute sweep counter.
# A block is identified by its position, ordered parameters and initial scale.
mutable struct _ParameterTuning
  names::Tuple
  initial::Matrix{Float64}
  moments::OnlineStats.CovMatrix
  covariance::Matrix{Float64}
end

const _ParameterBlocks = Dict{Int,_ParameterTuning}


_model_only(fit::MCMC{DiseaseGraph}) = fit.problem

function _with_rate_cache(prob::InferenceProblem)
  m = _with_rate_cache(prob.model)
  m === prob.model && return prob
  return InferenceProblem(m, prob.law, prob.data, prob.parameters, prob.priors, prob.hidden,
                          prob.nmax, prob.constraints, prob.substitution_parameters, prob.observation_index,
                          prob.target)
end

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
         priors=NamedTuple(), hidden=eachindex(model.initial), nmax=typemax(Int),
         constraints=EventWindow[], substitution_parameters=())
    MCMC(observations::HistoryObservations; kwargs...)

Fit a complete roster over fixed follow-up. `hidden` contains the people
whose entire paths can be resampled. For a subset, supply a supported
history to `start!` to specify the other paths. An empty set fixes all
paths. Observation data never implicitly fix a person's infection status.
An optional finite `nmax` restricts the target to at most that many jumps
per hidden person. Exceeding it rejects a proposal. Fixed paths are exempt.
Use `constraints` for [`EventWindow`](@ref) bounds or exact dates on just
part of a person's path. Under `conditioning=:legacy` supply a complete
history to `start!`. Only the times of its given transitions can change.
Use fixed follow-up to infer whether an episode occurred.

`parameters` contains fixed values and starting values. A named independent
continuous prior in `priors` makes that scalar parameter uncertain. Rate and
observation callbacks both receive the parameter named tuple. Starting
values are never copied from a simulation by `MCMC(observations)`.
In a PhyloILM, list the prior names for the substitution parameters in
`substitution_parameters` to enable `split_parameters=true` during sampling.
"""
function MCMC(m::EpidemicModel{M}, law, data;
              parameters::NamedTuple=NamedTuple(), priors::NamedTuple=NamedTuple(),
              hidden=eachindex(m.initial), nmax::Integer=typemax(Int), constraints=EventWindow[], substitution_parameters=()) where M
  law === nothing && data !== nothing && throw(ArgumentError("Missing observation law"))
  people = collect(Int, hidden)
  allunique(people) && all(i -> 1 <= i <= length(m.initial), people) ||
    throw(ArgumentError("Hidden individuals must be distinct roster indices"))
  nmax >= 0 || throw(ArgumentError("nmax must be nonnegative"))
  for (key, prior) in pairs(priors)
    haskey(parameters, key) || throw(ArgumentError("Missing starting value for $key"))
    prior isa ContinuousUnivariateDistribution ||
      throw(ArgumentError("Expected a continuous univariate prior for $key"))
  end
  p = _parameters_from_vector(parameters, priors, _parameter_vector(parameters, priors))
  if M === PhyloILM
    isempty(m.genetics.samples) && throw(ArgumentError("A genetic fit needs at least one sequence"))
  end
  block = Tuple(substitution_parameters)
  if !isempty(block)
    M === PhyloILM || throw(ArgumentError("Substitution parameters require a PhyloILM"))
    allunique(block) && all(k -> k isa Symbol && haskey(priors, k), block) ||
      throw(ArgumentError("Specify distinct substitution parameters with priors"))
  end
  problem = InferenceProblem(m, law, data, p, priors, people, Int(nmax), _constraints(m, constraints),
                             block, _observation_index(law, data))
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

# Legacy conditioning omits the waiting law of the first jump. It is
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
  isempty(fit.markov_chains) && return true
  reference = first(first(fit.markov_chains).draws).history
  return _matches_template(problem,reference,h)
end

function _matches_template(problem, reference, h)
  problem.model.conditioning === :legacy && !_same_marks(reference,h) && return false
  length(problem.hidden) == length(problem.model.initial) && return true
  hidden = Set(problem.hidden)
  fixed(path) = [(e.individual, e.transition, e.time) for e in path if !(e.individual in hidden)]
  return fixed(reference) == fixed(h)
end

function _allowed_path(problem, h)
  return h !== nothing && _within_limit(problem, h) && _satisfies(h, problem.constraints)
end

_supported(problem, h, p, score) = isfinite(_marginal(score)) && _has_support(problem.model, h, p)

function _candidate(work, problem, h, p)
  _allowed_path(problem, h) || return nothing
  score = _score!(work, problem.model, h, p, problem.law, problem.data, problem.priors;
                  incremental=true)
  return _supported(problem, h, p, score) ? score : nothing
end

# A collapsed update in a joint chain must restore the current conditional
# before another transition, diagnostic or saved draw can see the result.
function _complete(rng, m::EpidemicModel{TNILM}, h, p, score)
  links, term = _draw_sources(rng, m, h, p)
  return HistoryDraw(h, p, links, _with_source(score, term))
end
function _complete(rng, m::EpidemicModel{PhyloILM}, h, p, score, genetics=nothing)
  links, term = _draw_sources(rng, m, h, p)
  joint = HistoryScore(score.epidemic, term, score.observation, score.prior,
                       _genetic_score(m, h, p, links, genetics))
  return HistoryDraw(h, p, links, joint)
end
function _complete(rng, m::EpidemicModel{ILM}, h, p, score)
  return HistoryDraw(h, p, nothing, _with_source(score, 0.0))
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
  isfinite(_parameter_prior(p, priors)) || throw(ArgumentError("Invalid initial parameters"))
  return p
end

# Revisit every event, observation, parent and sequence from the initial
# conditions, without using any proposal workspace. For large static data
# an event table avoids scanning the entire pair matrix after every jump.
# Check callbacks with the unmodified, direct evaluation even if declared.
function _fresh_history_score(problem,draw)
  m, h = problem.model, draw.history
  table = length(m.initial) >= 128 && length(h.events) >= 64 &&
          all(r -> _declared_feature(r,false),values(m.rates))
  return replay(m,h,draw.parameters; sources=draw.sources,law=problem.law,
                data=problem.data,priors=problem.priors,incremental=table)
end

function _start_history(rng, problem::InferenceProblem{<:EpidemicModel{M}}, history, parameters, attempts, initializer, sources) where M
  m = problem.model
  work = LikelihoodWorkspace(m)
  guided = initializer isa GuidedStart
  if m.conditioning === :legacy && (guided || history === nothing)
    throw(ArgumentError("Legacy conditioning needs a supplied history with fixed events. Use fixed follow-up to sample event counts."))
  end
  guided || initializer === :simulation ||
    throw(ArgumentError("Choose GuidedStart() or :simulation as the initializer"))
  if history === nothing
    length(problem.hidden) == length(m.initial) ||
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
  disperse = guided && initializer.disperse && parameters === nothing && !isempty(problem.priors)
  conflict = "No supported starting history found"
  for attempt in 1:attempts
    p = _start_parameters(rng, problem, parameters, disperse)
    if guided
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
      draw = _complete(rng, m, h, p, score)
    else
      z = collect(Transmission, sources)
      draw = HistoryDraw(h, p, z, _joint_score(m, h, p, z, score))
    end
    if !isfinite(sum(draw.score))
      sources === nothing || throw(ArgumentError("Initial links or dated samples are incompatible"))
      conflict = "Dates, samples or parents have zero joint support"
      continue
    end
    if guided
      for pass in 1:initializer.refinement, i in shuffle(rng, problem.hidden)
        draw = apply_move(rng, ConditionalPath(i; max_grid=initializer.max_grid), problem, draw, work)
      end
    end
    # Always validate the start independently of any proposal scratch.
    check = _fresh_history_score(problem,draw)
    isfinite(sum(check)) || error("Initialization returned an unsupported state")
    state = HistoryDraw(draw.history, p, draw.sources, check)
    return _chain(DiseaseGraph, M, state, rng, _ParameterBlocks())
  end
  guided && throw(StartExhausted("Search stopped after $attempts attempts. $conflict"))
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

# Fixed inputs belong to the receiving fit, even when a draw originated
# elsewhere. Read only the estimated parameters in the fit's prior order.
function _fit_parameters(prob::InferenceProblem, d::Union{HistoryDraw,EpidemicState})
  isempty(prob.priors) && return prob.parameters
  for key in keys(prob.priors)
    haskey(d.parameters, key) || throw(ArgumentError("Draw is missing estimated parameter $key"))
  end
  x = _parameter_vector(d.parameters, prob.priors)
  return _parameters_from_vector(prob.parameters, prob.priors, x)
end

"""
    replay(fit::MCMC, state::EpidemicState; workspace=nothing)
    replay(fit::MCMC, draw::HistoryDraw; workspace=nothing)

Independently replay a saved history with the fit's model, data, priors
and fixed parameters. Only parameters with priors come from the draw.
Use model-level replay to specify other fixed inputs.
"""
replay(fit::MCMC, d::HistoryDraw; kwargs...) = replay(fit, d.state; kwargs...)

function replay(fit::MCMC{DiseaseGraph}, d::EpidemicState; workspace=nothing, incremental::Bool=false)
  prob = fit.problem
  _within_limit(prob, d.history) && _satisfies(d.history, prob.constraints) &&
    _same_fixed_paths(fit, d.history) ||
    return HistoryScore(0, 0, 0, -Inf, 0)
  return replay(prob.model, d.history, _fit_parameters(prob, d); law=prob.law, data=prob.data,
                priors=prob.priors, sources=d.transmissions, workspace=workspace, incremental=incremental)
end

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
        block = _ParameterTuning(names, copy(initial), OnlineStats.CovMatrix(), copy(initial))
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
  OnlineStats.fit!(block.moments, x)
  if refresh
    block.covariance = _adapted_covariance(block.moments, block.initial,
                                           block.covariance, regularization)
  end
end

# One-pass replicas own separate vectors even when all the numbers
# agree. Compare the contents before counting movement in an exchange.
function _state_changed(a::HistoryDraw{P,L,H}, b::HistoryDraw{P,L,H}) where {P,L,H<:Events}
  return _changed_risks(a.parameters.risk,b.parameters.risk) ||
         !isequal(a.parameters.substitution,b.parameters.substitution) ||
         _changed_dates(_stored_history(a),_stored_history(b)) ||
         _changed_links(_stored_links(a),_stored_links(b))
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
  # Storage order and editing IDs do not affect the sampled transmission assignments.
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
  problem = _with_rate_cache(original)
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
      random_path = move isa ResamplePath || (move isa ConditionalPath && move.individual == 0)
      for _ in 1:(random_path ? path_attempts : 1)
        state = _apply_step(rng, step, problem, state, work, interval)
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
  elseif model.conditioning === :legacy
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
           (model isa EpidemicModel{TNILM} && (isempty(steps) || model.conditioning === :legacy))
  return redraw ? (steps..., ResampleSources()) : steps
end

function _iterate_history!(rng, fit, n; moves=nothing, risk_update=nothing, distributed=false,
                           progress::Bool=false,
                           save_every::Integer=1, adapt_cov::Int=100, adapt_until::Int=0,
                           regularization::Real=1e-6, split_parameters::Bool=false,
                           _automatic::Bool=false, _path_attempts::Int=1, _recorder=nothing)
  save_every >= 0 || throw(ArgumentError("save_every must be nonnegative"))
  n >= 0 || throw(ArgumentError("Negative number of sweeps"))
  adapt_cov >= 0 && adapt_until >= 0 || throw(ArgumentError("Invalid adaptation interval or cutoff"))
  isfinite(regularization) && regularization >= 0 || throw(ArgumentError("Invalid regularization"))
  moves !== nothing && (risk_update !== nothing || split_parameters) &&
    throw(ArgumentError("Use explicit UpdateParameters moves or the default schedule options"))
  problem = _model_only(fit)
  steps = moves === nothing ? _default_moves(problem, risk_update, split_parameters) : moves
  return _advance_chains!(rng, fit, n, distributed, progress, _recorder) do stream, mc, show, channel, monitor
    _history_sweeps!(stream, mc, problem, n, steps, save_every, adapt_cov, adapt_until,
                     Float64(regularization), show, channel, monitor, _automatic, _path_attempts)
  end
end

"""
    iterate!([rng,] fit::MCMC{DiseaseGraph}, n; moves=nothing,
             risk_update=nothing, distributed=false, progress=false, save_every=1,
             split_parameters=false, adapt_cov=100, adapt_until=0, regularization=1e-6)

Run `n` complete sweeps of each chain. Retain initialization and every
`save_every`th completed sweep. Zero saves no additional draws. The
current state always advances, including on a distributed worker. Each move returns a
complete state. The default schedule omits path proposals when
`hidden` is empty. Otherwise it uses [`ResamplePath`](@ref), or
[`ConditionalPath`](@ref) if any hidden path has an exact event date.
Legacy conditioning keeps the event set fixed and uses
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
initial covariance throughout. See [`move_diagnostics`](@ref).

For one serial chain an explicit RNG drives the sweeps. Otherwise each
chain continues its own stream from initialization, independent of worker
placement. Load Pathogen and any named callbacks on all workers.
"""
iterate!(rng::AbstractRNG, fit::MCMC{DiseaseGraph}, n::Integer; kwargs...) =
  _iterate_history!(rng, fit, n; kwargs...)
iterate!(fit::MCMC{DiseaseGraph}, n::Integer; kwargs...) = _iterate_history!(nothing, fit, n; kwargs...)
