const _Source = Union{Nothing,EpisodeID}
const _SourceWeights = Dict{_Source,Float64}
const _SourceLog = Pair{_Source,Float64}

# A uniform component gives even a low-pressure origin a chance.
_mixed_origin(value,choices,mix) = _report_logadd(log(mix)-log(choices),log1p(-mix)+value)

function _require_sources(m)
  count, single = 0, nothing
  for (edge, rate) in zip(m.graph.transitions, values(m.rates))
    edge.acquisition || continue
    rate isa SourceRates ||
      throw(ArgumentError("Cannot attribute $(edge.name) without a source decomposition"))
    count += 1
    single = rate
  end
  return count == 1 ? single : nothing
end

function _check_history(m, h; prefix=false)
  window = prefix ? h.window[1] == m.window[1] && h.window[2] < m.window[2] : h.window == m.window
  h.initial == m.initial && window ||
    throw(ArgumentError(prefix ? "Continuation needs the same initial states, start date and a later endpoint" :
                        "History and model need the same initial states and follow-up"))
  g, other = m.graph, h.graph
  g === other && return
  (issetequal(g.states, other.states) && g.infectious == other.infectious &&
    g.episode_states == other.episode_states &&
    length(g.transitions) == length(other.transitions) &&
    all(t -> haskey(other.index, t.name) && transition(other, t.name) == t, g.transitions)) ||
      throw(ArgumentError("History and model use different disease graphs"))
  if h.ties === :course
    # Score the same eligibility order used when constructing the history.
    positions = _course_positions(g)
    for k in 2:length(h)
      a,b = h.events[k-1],h.events[k]
      if a.time == b.time && positions[a.transition] > positions[b.transition]
        throw(ArgumentError("Use the fitted course's transition order for simultaneous events"))
      end
    end
  end
end

function _source_terms(add!,m,r::SourceRates,p,states,active,i,period,buffer,indices)
  # Keep external pressure first, then use the supplied candidate order.
  # Hash table order depends on occurrence IDs and can change after recompilation.
  weights = buffer === nothing ? _SourceLog[] : empty!(buffer)
  prior = m.tnprior
  spark = _individual_rate(r.external, p, m.population, i, states, period)
  weight = prior === nothing ? 1.0 : prior.external[i]
  add!(weights, nothing, spark, weight)
  infectious = _infectious_filter(m.graph.infectious)
  pair = _bind_pair(r.pair,p)
  for j in (indices === nothing ? _candidates(r,i,states) : indices)
    i != j && (indices !== nothing || _is_infectious(infectious,states[j])) || continue
    value = _pair_rate(pair, p, m.population, i, j, states, period)
    weight = prior === nothing ? 1.0 : prior.internal[j, i]
    add!(weights, EpisodeID(j, active[j]), value, weight)
  end
  return weights
end

function _source_logs(m,r,p,states,active,i,period,buffer=nothing,indices=nothing)
  logs = _source_terms(_origin_log!,m,r,p,states,active,i,period,buffer,indices)
  return _normalize_origins!(logs)
end

# Without prior weights we can keep rates in their original units
# when only the chosen parent needs a log probability.
function _source_rates(m,r,p,states,active,i,period,buffer,indices=nothing)
  add!(rows,source,value,_) = value > 0 && push!(rows,source => value)
  return _source_terms(add!,m,r,p,states,active,i,period,buffer,indices)
end

# One scratch space per traversal. No history, saved link or probability
# table retains these mutable rows.
_source_buffer(n) = (states=Vector{Symbol}(undef, n), active=Vector{Int}(undef, n),
                     logs=_SourceLog[], infectious=n >= 64 ? BitSet() : nothing)

# Follow the path once, always using the episode and eligibility on the left
# of the acquisition. For a single posterior query, count earlier episodes
# but only evaluate weights for the requested child. Saved paths already
# have source support. A group can supply selected acquisition IDs.
# Joint scoring still checks every acquisition.
# Only consumers which finish with one child's weights before visiting the
# next may supply a reusable buffer. Joint parent proposals retain the rows.
function _each_source(f, m, h, p, request=nothing; ids=nothing, buffer=nothing, weights=_source_logs)
  # Specialize the traversal on the concrete source rate when every
  # acquisition uses the same transition.
  return _walk_sources(f,m,h,p,request,ids,buffer,_require_sources(m),weights)
end

function _walk_sources(f,m,h,p,request,ids,buffer,single,weights)
  states = buffer === nothing ? copy(h.initial) : copyto!(buffer.states, h.initial)
  active = buffer === nothing ? zeros(Int, length(states)) : fill!(buffer.active, 0)
  scratch = buffer === nothing ? nothing : buffer.logs
  # A full dense pass can follow the infectious roster in index order.
  # A selected child, sparse matrix or explicit candidate list keeps
  # its original traversal and order.
  infectious = _infectious_filter(m.graph.infectious)
  indices = if buffer !== nothing && buffer.infectious !== nothing &&
               (request === nothing || request.person === nothing) && ids === nothing &&
               single !== nothing && single.candidates === nothing && _sparse_pairs(single.pair) === nothing
    _infectious_indices!(buffer.infectious,states,m.graph.infectious)
  end
  request === nothing || fill!(request.ordinals, 0)
  for e in h
    edge = transition(m.graph, e.transition)
    i = e.individual
    if edge.acquisition
      request === nothing || (request.ordinals[i] += 1)
      if (ids === nothing || e.id in ids) &&
         (request === nothing || ((isnothing(request.person) || i == request.person) &&
                                  request.ordinals[i] == request.episode))
        r = single === nothing ? getproperty(m.rates, e.transition) : single
        period = _period(m, e.time)
        rows = weights(m, r, p, states, active, i, period, scratch, indices)
        isempty(rows) && return false
        f(EpisodeID(i, e.id), rows) || return false
        request === nothing || isnothing(request.person) || return true
      end
      active[i] = e.id
    end
    if indices !== nothing
      if _is_infectious(infectious,edge.to)
        push!(indices,i)
      elseif _is_infectious(infectious,edge.from)
        delete!(indices,i)
      end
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
  probabilities = Dict{EpisodeID,_SourceWeights}()
  supported = _each_source(m, h, p; buffer=_source_buffer(individuals(h))) do child, logs
    probabilities[child] = _SourceWeights(source => exp(value) for (source, value) in logs)
    return true
  end
  supported || throw(ArgumentError("No supported source for an acquisition"))
  return probabilities
end

function _try_draw_sources(rng, m, h, p, retained=nothing)
  fixed = retained === nothing ? nothing : Dict(l.child => l.source for l in retained)
  fixed === nothing || length(fixed) == length(retained) || return nothing
  links = Transmission[]
  sizehint!(links, min(length(h), individuals(h)))
  term, retained_term = Ref(0.0), Ref(0.0)
  direct = fixed === nothing && m.tnprior === nothing
  weights = direct ? _source_rates : _source_logs
  buffer = _source_buffer(individuals(h))
  supported = _each_source(m, h, p; buffer, weights) do child, options
    if fixed !== nothing && haskey(fixed, child)
      source = pop!(fixed, child)
      k = findfirst(pair -> first(pair) === source, options)
      k === nothing && return false
      selected = options[k]
      retained_term[] += last(selected)
    elseif direct
      selected = _draw_rate_origin(rng, options)
    else
      selected = _draw_origin(rng, options)
    end
    push!(links, Transmission(child, first(selected)))
    term[] += last(selected)
    return true
  end
  supported && (fixed === nothing || isempty(fixed)) || return nothing
  return (links=links, term=term[], retained_term=retained_term[])
end

function _draw_sources(rng, m, h, p, retained=nothing)
  result = _try_draw_sources(rng, m, h, p, retained)
  result === nothing && throw(ArgumentError("No supported source for an acquisition"))
  return result.links, result.term
end

"""
    sample_sources([rng,] model, history, parameters=NamedTuple())

Draw a coherent vector of [`Transmission`](@ref)s for one supported
history. Use a single retained history and its matching parameters for
each network, including for questions about entire clusters. Draws use
external pressure first, then the candidate list (roster order by default).
Editing occurrence IDs does not change this order.
"""
function sample_sources(rng::AbstractRNG, m::EpidemicModel, h::History, p=NamedTuple())
  m isa EpidemicModel{PhyloILM} &&
    throw(ArgumentError("Sequence evidence couples sources. Use a retained PhyloILM draw."))
  _check_history(m, h)
  return first(_draw_sources(rng, m, h, p))
end
sample_sources(m::EpidemicModel, h::History, p=NamedTuple()) = sample_sources(_default_rng(), m, h, p)

function _source_score(m, h, p, links, by_person=nothing; integrate=nothing)
  assignments = Dict{EpisodeID,_Source}()
  for link in links
    haskey(assignments, link.child) && return -Inf
    assignments[link.child] = link.source
  end
  total = Ref(0.0)
  # Joint genetic sums keep alternatives from several children simultaneously.
  buffer = integrate === nothing ? _source_buffer(individuals(h)) : nothing
  direct = integrate === nothing && m.tnprior === nothing
  weights = direct ? _source_rates : _source_logs
  supported = _each_source(m, h, p; buffer, weights) do child, options
    if integrate !== nothing && integrate(child, options)
      pop!(assignments, child, nothing)
      return true
    end
    haskey(assignments, child) || return false
    source = pop!(assignments, child)
    for (candidate, value) in options
      if candidate === source
        lp = direct ? _rate_logprob(value,_rate_scale(options)...) : value
        by_person === nothing || (by_person[child.individual] = lp)
        total[] += lp
        return true
      end
    end
    return false
  end
  return supported && isempty(assignments) ? total[] : -Inf
end

function _has_support(m, h, p)
  # Normalized conditional probabilities integrate to one unless a prior
  # removes every source at some acquisition. This check is unnecessary for
  # a finite epidemic score with no prior.
  return m.tnprior === nothing || _each_source((child, logs) -> true, m, h, p; buffer=_source_buffer(individuals(h)))
end

function _initial_sources(h)
  # Preserve the external flags for the four one-pass courses, including
  # people latent or removed at entry. Other graphs can specify these flags.
  roles = _one_pass_edges(h.graph)
  roles === nothing || return h.initial .!= roles.acquisition.from
  return [s in h.graph.episode_states for s in h.initial]
end

"""
    TransmissionNetwork(history, links; initial=...)

Build a person-level Boolean view of episode links if it is lossless.
Repeated acquisitions, including reinfection after an initial episode,
raise an error. For a custom graph, `initial` is an optional Boolean vector
of episodes already present at entry. It defaults to active episode states.
The four one-pass courses retain all initial nonsusceptible cases.

This conversion checks episode identities and infectious states. Use
`logtarget(problem, state)` to check whether the rates and observations
support those links.
"""
function TransmissionNetwork(h::History, links::AbstractVector{Transmission};
                             initial::AbstractVector{Bool}=_initial_sources(h))
  n = individuals(h)
  length(initial) == n || throw(DimensionMismatch("Initial flags must match the roster"))
  network = TransmissionNetwork(n)
  network.external .= initial
  assignments = Dict{EpisodeID,_Source}()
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
      child = EpisodeID(i, e.id)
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

# In a one-pass network an entry episode has no observed acquisition and
# therefore no incoming link to score. Finite dates supply every other ID.
function _episode_links(h::History, net::TransmissionNetwork)
  n = individuals(h)
  n == individuals(net) || throw(DimensionMismatch("Network and history rosters differ"))
  seen = _initial_sources(h)
  ids = zeros(Int, n)
  links = Transmission[]
  for e in acquisitions(h)
    i = e.individual
    seen[i] && throw(ArgumentError("A person network cannot represent repeated episodes"))
    source = nothing
    for k in nzrange(net.internal, i)
      nonzeros(net.internal)[k] || continue
      j = rowvals(net.internal)[k]
      seen[j] && source === nothing || throw(ArgumentError("Invalid source for individual $i"))
      source = EpisodeID(j, ids[j])
    end
    net.external[i] == (source === nothing) ||
      throw(ArgumentError("Expected exactly one source for individual $i"))
    push!(links, Transmission(EpisodeID(i, e.id), source))
    ids[i] = e.id
    seen[i] = true
  end
  # Only a finite acquisition may have a parent. Entry flags still
  # distinguish initial cases from people who never had an episode.
  for i in 1:n
    ids[i] == 0 || continue
    net.external[i] == seen[i] && !any(k -> nonzeros(net.internal)[k], nzrange(net.internal, i)) ||
      throw(ArgumentError("Inconsistent entry or incoming link for individual $i"))
  end
  return links
end
