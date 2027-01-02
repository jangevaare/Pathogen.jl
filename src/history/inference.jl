# Each adaptive block has private moments and an absolute sweep counter.
# A block is identified by its position, ordered parameters and initial scale.
mutable struct _ParameterTuning
  names::Tuple
  initial::Matrix{Float64}
  moments::RunningCovariance
  covariance::Matrix{Float64}
end

const _ParameterBlocks = Dict{Int,_ParameterTuning}


_model_only(fit::MCMC) = fit.problem

function Base.show(io::IO, fit::MCMC)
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
part of a person's path. Under `conditioning=:first_event`, first bind
a complete case series or an `event_roster`. Only its dates can change.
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
MCMC(m::EpidemicModel, law, data; kwargs...) = MCMC(InferenceProblem(m,law,data; kwargs...))

function _graph_fit(problem::InferenceProblem{<:EpidemicModel{M}}) where M
  p = problem.parameters
  links = M === ILM ? Nothing : Vector{Transmission}
  chain = MarkovChain{M,HistoryDraw{typeof(p),links,History},_ParameterBlocks}
  return _fit(M, problem, chain)
end
MCMC(m::EpidemicModel, law=m.observations; data=nothing, kwargs...) =
  MCMC(InferenceProblem(m, law, data; kwargs...))
MCMC(obs::HistoryObservations; kwargs...) = MCMC(InferenceProblem(obs;kwargs...))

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
# Check callbacks directly at initialization. At the periodic reset a fresh
# table also handles declared local rates, independently of any move cache.
_checked_incremental(m,h; checkpoint=false) =
  length(m.initial) >= 128 && length(h.events) >= 64 &&
  all(r -> _declared_feature(r,checkpoint),values(m.rates))
function _fresh_history_score(problem,draw; checkpoint=false)
  m, h = problem.model, draw.history
  table = _checked_incremental(m,h;checkpoint)
  return replay(m,h,draw.parameters; sources=draw.sources,law=problem.law,
                data=problem.data,priors=problem.priors,incremental=table)
end

# Two independently movable dates cannot start at the same instant. A
# continuous displacement could separate them but never return to the tie.
# A known date or an exact duration is different. It removes a free choice.
function _check_starting_dates(problem, history)
  problem.model.conditioning === :first_event || return
  events = history.events
  any(i -> events[i-1].time == events[i].time, 2:length(events)) || return
  for event in _date_groups(problem, history)
    # A zero displacement checks for an accidental tie without changing
    # the dates. Use the same groups and reverse check as a real update.
    _shift_dates(problem, history, event, 0.0) === nothing || continue
    throw(ArgumentError("Give independent events different starting times. " *
                        "If the dates are known, bind them with EventWindow or an exact duration."))
  end
end

function _start_history(rng, problem::InferenceProblem{<:EpidemicModel{M}}, history, parameters, attempts, initializer, sources; search=false) where M
  m = problem.model
  work = LikelihoodWorkspace(m)
  cases = history === nothing && _has_case_roster(problem)
  roster = history === nothing ? problem.evidence.event_roster : nothing
  guided = initializer isa GuidedStart
  if history !== nothing
    _check_history(m,history)
    _matches_evidence(problem,history) ||
      throw(ArgumentError("The supplied history conflicts with the fixed paths or event roster."))
  elseif !cases && roster === nothing && problem.evidence.fixed_paths !== nothing
    if isempty(problem.hidden)
      history = problem.evidence.fixed_paths
      guided = false
    else
      guided || throw(ArgumentError("Use GuidedStart() to simulate around fixed paths."))
      history = problem.evidence.fixed_paths
    end
  end
  if guided && !cases && m.conditioning === :first_event
    throw(ArgumentError("Use the known event roster to draw dates under first-event conditioning."))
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
    elseif roster !== nothing
      proposal = _fixed_membership_dates(rng,problem,roster)
      proposal === nothing && continue
      h = proposal.history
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
    _check_starting_dates(problem, h)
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
    return _chain(M, state, rng, _ParameterBlocks(); analysis_id=problem.analysis_id)
  end
  (guided || cases || roster !== nothing || search) && throw(StartExhausted("Search stopped after $attempts attempts. $conflict"))
  throw(ArgumentError("$conflict. Supply a feasible history or choose GuidedStart()"))
end

"""
    start!([rng,] fit, chains=1; history=nothing, parameters=nothing,
           attempts=1000, distributed=false, threaded=false, initializer=:auto, sources=nothing)

Start independent chains. Supply a supported history and optionally
its transmission links, or use forward simulation. With no history,
`:auto` uses the bound case series, or guides the start with hard
constraints, observations and fixed paths when feasible. With no such
evidence it uses forward simulation. A supplied history must agree with
the study evidence. Give independently movable dates distinct starting
times. Bind known simultaneous events as evidence. The first row is initialization.
Use `threaded=true` for independent starts on Julia threads when your
callbacks are thread-safe, or `distributed=true` for worker processes.
"""
function start!(rng::AbstractRNG, fit::MCMC, chains::Integer=1;
                history=nothing, distributed::Bool=false, threaded::Bool=false, kwargs...)
  scheduler = _chain_scheduler(distributed,threaded)
  chains > 0 || throw(ArgumentError("chains must be positive"))
  problem = _model_only(fit)
  options = _start_options(problem, history, 100000, (;kwargs...))
  if history !== nothing
    _check_history(problem.model, history)
    _matches_evidence(problem, history) ||
      throw(ArgumentError("The starting history conflicts with the fixed paths or event roster."))
  end
  seeds = rand(rng, UInt64, chains)
  initialize_one(seed) = _start_history(MersenneTwister(seed), problem, history, options.parameters,
                                         options.attempts, options.initializer, options.sources)
  results = _chain_jobs(seeds, scheduler, false, 1, "Initialization progress") do seed, channel
    initialize_one(seed)
  end
  append!(fit.markov_chains, results)
  return fit
end
start!(fit::MCMC, args...; kwargs...) = start!(_default_rng(), fit, args...; kwargs...)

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

_apply_step(rng, step, problem, old, work, interval) =
  _apply_step(rng, step.move, step, problem, old, work, interval)

function _apply_step(rng, move, step, problem, old, work, interval)
  block = step.block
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

function _prepare_steps(mc,problem,moves)
  return map(enumerate(moves)) do pair
    _prepare_move(mc,problem,last(pair),first(pair))
  end
end

# Give a random path move its next person without changing the public
# move, source block, diagnostic counter or tuning index.
struct _PathAt{M}
  move::M
  person::Int
end
_path_at(m,i) = _PathAt(m,i)
_path_at(m::WithSources,i) = WithSources(_path_at(m.move,i))
apply_move(rng,at::_PathAt,problem,draw,work) =
  _selected_path(rng,at.move,problem,draw,work,at.person)

# Reset the order before every pass, including after an interruption.
# A uniform prefix of the same fixed roster does not depend on a draw.
function _next_person!(rng, order, hidden, attempt)
  j = mod1(attempt,length(hidden))
  j == 1 && copyto!(order,hidden)
  k = rand(rng,j:length(hidden))
  order[j],order[k] = order[k],order[j]
  return order[j]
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
  steps = _prepare_steps(mc,problem,moves)
  order = path_attempts > 1 && length(problem.hidden) > 1 ? similar(problem.hidden) : nothing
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
      for j in 1:(random_path ? path_attempts : 1)
        if random_path && order !== nothing
          person = _next_person!(rng,order,problem.hidden,j)
          state = _apply_step(rng,_path_at(move,person),step,problem,state,work,interval)
        else
          state = _apply_step(rng, step, problem, state, work, interval)
        end
        accepted_parameters === nothing || (accepted_parameters[] = state.parameters)
      end
    end
    # Limit rounding drift from local differences. Use the absolute sweep
    # so splitting a run never changes its numerical path. On a fully
    # observed history parameter updates use absolute scores throughout.
    if (mc.iterations + 1) % 256 == 0 && !isempty(problem.hidden) && _has_local_rates(problem.model)
      work.profile = nothing
      score = _fresh_history_score(original,state;checkpoint=true)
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
  elseif _unordered_dates(problem) !== nothing
    (SwapPaths(),)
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
             risk_update=nothing, distributed=false, threaded=false, progress=false,
             save_every=1,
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

With one local chain an explicit RNG drives the sweeps. Otherwise each
chain continues its own stream from initialization. Use `threaded=true`
to run independent chains on Julia threads. Callbacks and custom moves
must be thread-safe and treat shared inputs as read-only. Alternatively,
use `distributed=true` and load Pathogen and named callbacks on all workers.
"""
iterate!(rng::AbstractRNG, fit::MCMC, n::Integer; kwargs...) =
  _iterate_history!(rng, fit, n; kwargs...)
iterate!(fit::MCMC, n::Integer; kwargs...) = _iterate_history!(nothing, fit, n; kwargs...)
