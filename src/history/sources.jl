"""
    Episode(individual, id)

An episode is identified by a person and the occurrence ID of its
acquisition. ID zero denotes an episode already present at the start.
"""
struct Episode
  individual::Int
  id::Int
end

"""One directed link to a child episode. `nothing` denotes external pressure."""
struct EpisodeLink
  child::Episode
  source::Union{Nothing,Episode}
end

const _Source = Union{Nothing,Episode}
const _SourceWeights = Dict{_Source,Float64}
const _SourceLog = Pair{_Source,Float64}

function _require_sources(m)
  for (edge, rate) in zip(m.graph.transitions, values(m.rates))
    if edge.acquisition && !(rate isa SourceRates)
      throw(ArgumentError("Cannot attribute $(edge.name) without a source decomposition"))
    end
  end
end

function _check_history(m, h)
  h.initial == m.initial && h.window == m.window ||
    throw(ArgumentError("History and model need the same initial states and follow-up"))
  g, other = m.graph, h.graph
  g === other && return
  # State and transition declaration order and plot settings are immaterial.
  (issetequal(g.states, other.states) && g.infectious == other.infectious &&
    length(g.transitions) == length(other.transitions) &&
    all(t -> haskey(other.index, t.name) && transition(other, t.name) == t, g.transitions)) ||
      throw(ArgumentError("History and model use different disease graphs"))
end

function _source_logs(m, r::SourceRates, p, states, active, i, period)
  # Keep external pressure first, then use the supplied candidate order.
  # Hash table order depends on occurrence IDs and can change after recompilation.
  weights = _SourceLog[]
  prior = m.tnprior
  spark = _individual_rate(r.external, p, m.population, i, states, period)
  weight = prior === nothing ? 1.0 : prior.external[i]
  if spark > 0 && weight > 0
    push!(weights, _SourceLog(nothing, log(spark) + log(weight)))
  end
  for j in _candidates(r, i, states)
    _eligible(m, states, i, j) || continue
    value = _pair_rate(r.pair, p, m.population, i, j, states, period)
    weight = prior === nothing ? 1.0 : prior.internal[j, i]
    if value > 0 && weight > 0
      push!(weights, _SourceLog(Episode(j, active[j]), log(value) + log(weight)))
    end
  end
  isempty(weights) && return weights
  peak = maximum(last, weights)
  normalizer = log(sum(exp(x - peak) for (_, x) in weights))
  for k in eachindex(weights)
    source, value = weights[k]
    weights[k] = _SourceLog(source, (value - peak) - normalizer)
  end
  return weights
end

# Follow the path once, always using the episode and eligibility on the left
# of the acquisition. For a single posterior query, count earlier episodes
# but only evaluate weights for the requested child. Saved paths already
# have source support. Joint scoring still checks every acquisition.
function _each_source(f, m, h, p, request=nothing)
  _require_sources(m)
  states = copy(h.initial)
  active = zeros(Int, length(states))
  request === nothing || fill!(request.ordinals, 0)
  for e in h
    edge = transition(m.graph, e.transition)
    i = e.individual
    if edge.acquisition
      request === nothing || (request.ordinals[i] += 1)
      if request === nothing || (i == request.person && request.ordinals[i] == request.episode)
        r = getproperty(m.rates, e.transition)
        period = 1 + searchsortedlast(m.changes, e.time)
        logs = _source_logs(m, r, p, states, active, i, period)
        isempty(logs) && return false
        f(Episode(i, e.id), logs) || return false
        request === nothing || return true
      end
      active[i] = e.id
    end
    states[i] = edge.to
  end
  return true
end

"""
    source_probabilities(model, history, parameters=NamedTuple())

Conditional probabilities at each acquisition, keyed by child and then
source episode. The external source is `nothing`. Requires decomposed
hazards and no additional source-dependent evidence.
"""
function source_probabilities(m::EpidemicModel, h::History, p=NamedTuple())
  _check_history(m, h)
  probabilities = Dict{Episode,_SourceWeights}()
  supported = _each_source(m, h, p) do child, logs
    probabilities[child] = _SourceWeights(source => exp(value) for (source, value) in logs)
    return true
  end
  supported || throw(ArgumentError("No supported source for an acquisition"))
  return probabilities
end

function _draw_sources(rng, m, h, p)
  links = EpisodeLink[]
  term = 0.0
  supported = _each_source(m, h, p) do child, logs
    u = rand(rng)
    selected = last(logs)
    for option in logs
      u -= exp(last(option))
      if u < 0
        selected = option
        break
      end
    end
    push!(links, EpisodeLink(child, first(selected)))
    term += last(selected)
    return true
  end
  supported || throw(ArgumentError("No supported source for an acquisition"))
  return links, term
end

"""
    sample_sources([rng,] model, history, parameters=NamedTuple())

Draw a coherent vector of [`EpisodeLink`](@ref)s for one supported
history. Use a single retained history and its matching parameters for
each network, including for questions about entire clusters. Draws use
external pressure first, then the candidate list (roster order by default).
Editing occurrence IDs does not change this order.
"""
function sample_sources(rng::AbstractRNG, m::EpidemicModel, h::History, p=NamedTuple())
  _check_history(m, h)
  return first(_draw_sources(rng, m, h, p))
end
sample_sources(m::EpidemicModel, h::History, p=NamedTuple()) = sample_sources(_default_rng(), m, h, p)

function _source_score(m, h, p, links)
  assignments = Dict{Episode,_Source}()
  for link in links
    haskey(assignments, link.child) && return -Inf
    assignments[link.child] = link.source
  end
  total = 0.0
  supported = _each_source(m, h, p) do child, logs
    haskey(assignments, child) || return false
    source = pop!(assignments, child)
    for (candidate, value) in logs
      if candidate === source
        total += value
        return true
      end
    end
    return false
  end
  return supported && isempty(assignments) ? total : -Inf
end

function _has_support(m, h, p)
  # Normalized conditional probabilities integrate to one unless a prior
  # removes every source at some acquisition. This check is unnecessary for
  # a finite epidemic score with no prior.
  return m.tnprior === nothing || _each_source((child, logs) -> true, m, h, p)
end

function _initial_sources(h)
  # Preserve the external flags for the four one-pass courses, including
  # people latent or removed at entry. Other graphs can specify these flags.
  for S in (SI, SIR, SEI, SEIR)
    if issetequal(h.graph.transitions, _course(S)) && issetequal(h.graph.states, convert(Tuple, S))
      return h.initial .!= State_S
    end
  end
  return [s in h.graph.infectious for s in h.initial]
end

"""
    TransmissionNetwork(history, links; initial=...)

Build a person-level Boolean view of episode links if it is lossless.
Repeated acquisitions, including reinfection after an initial episode,
raise an error. For a custom graph, `initial` is an optional Boolean vector
of episodes already present at entry. It defaults to infectious states.
The four one-pass courses retain all initial nonsusceptible cases.

This conversion checks episode identities and infectious states. Use
`replay` to check rate support under a particular model and parameters.
"""
function TransmissionNetwork(h::History, links::AbstractVector{EpisodeLink};
                             initial::AbstractVector{Bool}=_initial_sources(h))
  n = individuals(h)
  length(initial) == n || throw(DimensionMismatch("Initial flags must match the roster"))
  network = TransmissionNetwork(n)
  network.external .= initial
  assignments = Dict{Episode,_Source}()
  for link in links
    haskey(assignments, link.child) && throw(ArgumentError("Duplicate child episode"))
    assignments[link.child] = link.source
  end
  active = zeros(Int, n)
  states = copy(h.initial)
  for e in h
    edge = transition(h.graph, e.transition)
    i = e.individual
    if edge.acquisition
      !initial[i] && active[i] == 0 ||
        throw(ArgumentError("Repeated episodes require an edge list"))
      child = Episode(i, e.id)
      haskey(assignments, child) || throw(ArgumentError("Missing source for $child"))
      source = pop!(assignments, child)
      if source === nothing
        network.external[i] = true
      else
        j = source.individual
        1 <= j <= n && i != j && states[j] in h.graph.infectious &&
          source.id == active[j] && (source.id != 0 || initial[j]) ||
          throw(ArgumentError("Ineligible source episode $source"))
        network.internal[j, i] = true
      end
      active[i] = e.id
    end
    states[i] = edge.to
  end
  isempty(assignments) || throw(ArgumentError("Links contain an unknown acquisition"))
  return network
end
