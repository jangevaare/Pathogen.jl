# The problem travels to a worker without the other chains' saved histories.
struct InferenceProblem{M,L,D,P,R}
  model::M
  law::L
  data::D
  parameters::P
  priors::R
  hidden::Vector{Int}
  nmax::Int
  constraints::Vector{EventWindow}
end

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
         priors=NamedTuple(), hidden=eachindex(model.initial), nmax=typemax(Int),
         constraints=EventWindow[])
    MCMC(observations::HistoryObservations; kwargs...)

Fit a complete roster over fixed follow-up. `hidden` contains the people
whose entire paths can be resampled. For a subset, supply a supported
history to `start!` to specify the other paths. An empty set fixes all
paths. Observation data never implicitly fix a person's infection status.
An optional finite `nmax` restricts the target to at most that many jumps
per hidden person. Exceeding it rejects a proposal. Fixed paths are exempt.
Use `constraints` for [`EventWindow`](@ref) bounds or exact dates on just
part of a person's path.

`parameters` contains fixed values and starting values. A named independent
continuous prior in `priors` makes that scalar parameter uncertain. Rate and
observation callbacks both receive the parameter named tuple. Starting
values are never copied from a simulation by `MCMC(observations)`.
"""
function MCMC(m::EpidemicModel{M}, law=nothing, data=nothing;
              parameters::NamedTuple=NamedTuple(), priors::NamedTuple=NamedTuple(),
              hidden=eachindex(m.initial), nmax::Integer=typemax(Int), constraints=EventWindow[]) where M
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
  problem = InferenceProblem(m, law, data, p, priors, people, Int(nmax), _constraints(m, constraints))
  links = M === ILM ? Nothing : Vector{Transmission}
  chain = MarkovChain{DiseaseGraph,M,HistoryDraw{typeof(p),links,History},Nothing}
  return _fit(DiseaseGraph, M, problem, chain)
end
MCMC(obs::HistoryObservations; kwargs...) = MCMC(obs.model, obs.law, obs.data; kwargs...)

function _within_limit(problem, h)
  length(h) <= problem.nmax && return true
  counts = zeros(Int, individuals(h))
  for e in h
    counts[e.individual] += 1
  end
  return all(i -> counts[i] <= problem.nmax, problem.hidden)
end

# The first supported start defines the data for people with known paths.
# Ignore arbitrary editing IDs when checking a dispersed start or a replay.
function _same_fixed_paths(fit, h)
  problem = fit.problem
  isempty(fit.markov_chains) && return true
  length(problem.hidden) == length(problem.model.initial) && return true
  reference = first(first(fit.markov_chains).draws).history
  hidden = Set(problem.hidden)
  fixed(path) = [(e.individual, e.transition, e.time) for e in path if !(e.individual in hidden)]
  return fixed(reference) == fixed(h)
end

function _candidate(work, problem, h, p)
  h === nothing && return nothing
  _within_limit(problem, h) && _satisfies(h, problem.constraints) || return nothing
  score = _score!(work, problem.model, h, p, problem.law, problem.data, problem.priors)
  isfinite(_marginal(score)) && _has_support(problem.model, h, p) || return nothing
  return score
end

# A collapsed update in a joint chain must restore the current conditional
# before another transition, diagnostic or saved draw can see the result.
function _complete(rng, m::EpidemicModel{TNILM}, h, p, score)
  links, term = _draw_sources(rng, m, h, p)
  return HistoryDraw(h, p, links, _with_source(score, term))
end
function _complete(rng, m::EpidemicModel{PhyloILM}, h, p, score)
  links, term = _draw_sources(rng, m, h, p)
  joint = HistoryScore(score.epidemic, term, score.observation, score.prior,
                       _genetic_score(m, h, p, links))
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

function _start_history(rng, problem::InferenceProblem{<:EpidemicModel{M}}, history, parameters, attempts, initializer, sources) where M
  m = problem.model
  work = LikelihoodWorkspace(m)
  guided = initializer isa GuidedStart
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
        h = _guided_start(rng, problem, p, history, initializer, 1)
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
        draw = apply_move(rng, ConditionalPath(i), problem, draw, work)
      end
    end
    # Always validate the start independently of any proposal scratch.
    check = replay(m, draw.history, p; sources=draw.sources, law=problem.law,
                   data=problem.data, priors=problem.priors)
    isfinite(sum(check)) || error("Initialization returned an unsupported state")
    state = HistoryDraw(draw.history, p, draw.sources, check)
    return _chain(DiseaseGraph, M, state, rng, nothing)
  end
  guided && throw(StartExhausted("Search stopped after $attempts attempts. $conflict"))
  throw(ArgumentError("$conflict. Supply a feasible history or choose GuidedStart()"))
end

"""
    start!([rng,] fit, chains=1; history=nothing, parameters=nothing,
           attempts=1000, distributed=false, initializer=:simulation, sources=nothing)

Start independent chains. Supply a supported history and optionally
its transmission links, or use forward simulation. For strong evidence,
`initializer=GuidedStart()` constructs hidden paths from observations.
With guided starts a supplied history specifies only the non-hidden paths.
Fixed paths must agree across starts. The first row is initialization.
"""
function start!(rng::AbstractRNG, fit::MCMC{DiseaseGraph}, chains::Integer=1;
                history=nothing, parameters=nothing, attempts::Integer=1000,
                distributed::Bool=false, initializer=:simulation, sources=nothing)
  chains > 0 && attempts > 0 || throw(ArgumentError("chains and attempts must be positive"))
  problem = _model_only(fit)
  if history !== nothing
    _same_fixed_paths(fit, history) ||
      throw(ArgumentError("Fixed paths differ from the first start. Use a separate fit for different data"))
  end
  seeds = rand(rng, UInt64, chains)
  initialize_one(seed) = _start_history(MersenneTwister(seed), problem, history, parameters,
                                         attempts, initializer, sources)
  results = distributed ? pmap(initialize_one, seeds) : map(initialize_one, seeds)
  append!(fit.markov_chains, results)
  return fit
end
start!(fit::MCMC{DiseaseGraph}, args...; kwargs...) = start!(_default_rng(), fit, args...; kwargs...)

# Fixed inputs belong to the receiving fit, even when a draw originated
# elsewhere. Read only the estimated parameters in the fit's prior order.
function _fit_parameters(prob::InferenceProblem, d::HistoryDraw)
  isempty(prob.priors) && return prob.parameters
  for key in keys(prob.priors)
    haskey(d.parameters, key) || throw(ArgumentError("Draw is missing estimated parameter $key"))
  end
  x = _parameter_vector(d.parameters, prob.priors)
  return _parameters_from_vector(prob.parameters, prob.priors, x)
end

"""
    replay(fit::MCMC{DiseaseGraph}, draw::HistoryDraw; workspace=nothing)

Independently replay a saved history with the fit's model, data, priors
and fixed parameters. Only parameters with priors come from the draw.
Use model-level replay to specify other fixed inputs.
"""
function replay(fit::MCMC{DiseaseGraph}, d::HistoryDraw; workspace=nothing)
  prob = fit.problem
  _within_limit(prob, d.history) && _satisfies(d.history, prob.constraints) &&
    _same_fixed_paths(fit, d.history) ||
    return HistoryScore(0, 0, 0, -Inf, 0)
  return replay(prob.model, d.history, _fit_parameters(prob, d); law=prob.law, data=prob.data,
                priors=prob.priors, sources=d.sources, workspace=workspace)
end

function _history_sweeps!(rng, mc, problem, n, moves, save_every)
  work = LikelihoodWorkspace(problem.model)
  for sweep in 1:n
    state = mc.current
    for move in moves
      state = apply_move(rng, move, problem, state, work)
    end
    _advance!(mc, state, save_every)
  end
  return mc
end

function _iterate_history!(rng, fit, n; moves=nothing, risk_update=nothing, distributed=false, save_every::Integer=1)
  save_every >= 0 || throw(ArgumentError("save_every must be nonnegative"))
  n >= 0 || throw(ArgumentError("Negative number of sweeps"))
  moves !== nothing && risk_update !== nothing &&
    throw(ArgumentError("Specify UpdateParameters within moves or use risk_update"))
  if moves === nothing
    steps = (ResamplePath(), UpdateParameters(risk_update))
    if fit.problem.model isa EpidemicModel{PhyloILM}
      steps = (steps..., ResampleSources())
    end
  else
    steps = moves
  end
  chains = fit.markov_chains
  isempty(chains) && throw(ArgumentError("Call start! before iterate!"))
  n == 0 && return fit
  problem = _model_only(fit)
  if length(chains) == 1 && !distributed && rng !== nothing
    _history_sweeps!(rng, first(chains), problem, n, steps, save_every)
  else
    advance_one(mc) = _history_sweeps!(mc.chain_rng, mc, problem, n, steps, save_every)
    if distributed
      chunks = pmap(advance_one, _checkpoint.(chains))
      foreach(_append_chunk!, chains, chunks)
    else
      foreach(advance_one, chains)
    end
  end
  return fit
end

"""
    iterate!([rng,] fit::MCMC{DiseaseGraph}, n; moves=(ResamplePath(), UpdateParameters()),
             risk_update=nothing, distributed=false, save_every=1)

Run `n` complete sweeps of each chain. Retain initialization and every
`save_every`th completed sweep. Zero saves no additional draws. The
current state always advances, including on a distributed worker. Each move returns a
complete state. The default parameter proposal draws from the priors.
A supplied `risk_update(rng, logdensity, current)` replaces that transition.
Its vector is ordered by the keys in `priors` and its target integrates
out the sources. Use either `moves` or `risk_update`.

For one serial chain an explicit RNG drives the sweeps. Otherwise each
chain continues its own stream from initialization, independent of worker
placement. Load Pathogen and any named callbacks on all workers.
"""
iterate!(rng::AbstractRNG, fit::MCMC{DiseaseGraph}, n::Integer; kwargs...) =
  _iterate_history!(rng, fit, n; kwargs...)
iterate!(fit::MCMC{DiseaseGraph}, n::Integer; kwargs...) = _iterate_history!(nothing, fit, n; kwargs...)
