# Sequence guide for the synthetic SIR PhyloILM benchmark. A transmission
# splits the carrier's timeline and starts the recipient's at the same node.
# A sample constrains the state on its carrier's timeline at a fixed date.
struct GraftGuide
    dates::Vector{Float64}
    timelines::Vector{Vector{Int}}
    inside::Array{Float64,3}
    before_edge::Array{Float64,3}
    after_timeline::Array{Float64,3}
    focal::Int
    rate::Float64
end

const _GRAFT_UNIFORM = (0.25, 0.25, 0.25, 0.25)
const _GRAFT_ONES = (1.0, 1.0, 1.0, 1.0)

@inline _graft_sum(v) = (v[1] + v[2]) + (v[3] + v[4])
@inline _graft_column(a, s, v) = @inbounds (a[1,s,v], a[2,s,v], a[3,s,v], a[4,s,v])

@inline function _graft_set!(a, s, v, column)
    @inbounds for k in 1:4
        a[k,s,v] = column[k]
    end
    return nothing
end

@inline function _graft_normalize(v)
    total = _graft_sum(v)
    total >= floatmin(Float64) || return _GRAFT_UNIFORM
    return map(x -> x / total, v)
end

@inline function _graft_mix(v, weights)
    decay, uniform = weights
    return map(x -> decay * x + uniform, v)
end

@inline function _graft_weights(rate, gap)
    x = -rate * gap
    return exp(x), -0.25 * expm1(x)
end

@inline _graft_sample(v, ::Nothing, s) = v
@inline function _graft_sample(v, data::BitMatrix, s)
    return ntuple(k -> @inbounds(v[k] * data[k,s]), Val(4))
end

function _graft_observation(sequences, j, sites)
    seq = sequences[j]
    seq isa RNASeq && length(seq) == sites ||
        throw(ArgumentError("Graft guide needs a sequence of length $sites for person $j"))
    return seq.data
end

function _graft_forest(events, obs, network, i)
    infection = events.infection
    people = eachindex(infection)
    root = findfirst(j -> j != i && infection[j] == -Inf, people)
    root !== nothing && network.external[root] && count(network.external) == 1 ||
        throw(ArgumentError("Graft guide needs one initial case"))
    obs.infection[root] == -Inf ||
        throw(ArgumentError("Graft guide needs an initial sample at the tree start"))
    root_sequence = obs.seq[root]
    root_sequence isa RNASeq || throw(ArgumentError("Graft guide needs an initial sequence"))
    sites = length(root_sequence)

    schedule = Tuple{Float64,Bool,Int}[]
    start = Inf
    for j in people
        # Both the incoming edge of i and its acquisition date are absent.
        if j != i && isfinite(infection[j])
            start = min(start, infection[j])
            push!(schedule, (infection[j], false, j))
        end
        removal = events.removal[j]
        isfinite(removal) && (start = min(start, removal))
        if j == i || (j != root && isfinite(infection[j]))
            sampled = obs.infection[j]
            isfinite(sampled) || throw(ArgumentError("Graft guide needs a sample for person $j"))
            push!(schedule, (sampled, true, j))
        end
    end
    isfinite(start) || throw(ArgumentError("Graft guide needs a fixed first finite event"))
    sort!(schedule) # Transmissions precede observations at the same date.

    n = length(schedule) + 1
    dates = Vector{Float64}(undef, n)
    parents = zeros(Int, n)
    children = fill((0, 0), n)
    samples = Union{Nothing,BitMatrix}[nothing for _ in 1:n]
    timelines = [Int[] for _ in people]
    background = falses(n)
    dates[1], samples[1], background[1] = start, root_sequence.data, true
    push!(timelines[root], 1)
    focal = 0
    for (k, (date, sample, j)) in enumerate(schedule)
        node = k + 1
        dates[node] = date
        if sample
            carrier = j
            samples[node] = _graft_observation(obs.seq, j, sites)
        else
            carrier = Pathogen._source(j, network)
            carrier !== nothing || throw(ArgumentError("Missing parent for person $j"))
        end

        line = timelines[carrier]
        if isempty(line)
            carrier == i || throw(ArgumentError("An event precedes its carrier's acquisition"))
            focal = node
        else
            parent = last(line)
            parents[node] = parent
            background[node] = background[parent]
            left, right = children[parent]
            right == 0 || throw(ArgumentError("A transmission has more than two lineages"))
            children[parent] = left == 0 ? (node, 0) : (left, node)
        end
        push!(line, node)
        sample || push!(timelines[j], node)
    end
    for line in timelines
        isempty(line) || background[first(line)] || empty!(line)
    end
    return (; dates, parents, children, samples, timelines, background, focal, sites)
end

function _graft_buffers(events, observations)
    people = length(events.infection)
    root = findfirst(==(-Inf), events.infection)
    sites = length(observations.seq[root])
    # One initial sample, two nodes per acquired case and one detached
    # acquisition. Neither node count nor alignment length changes in a sweep.
    n = 2count(isfinite, events.infection)
    inside = Array{Float64,3}(undef, 4, sites, n)
    return (; inside, to_parent=similar(inside), before_edge=similar(inside),
            after_timeline=Array{Float64,3}(undef, 4, sites, people))
end

"""
    graft_guide(m, events, network, sm, i, buffers=nothing)

Prune out recipient i and retain the messages needed to score reattachments.
The benchmark supplies a non-earliest acquired recipient and fixes all other
acquisition, removal, and sampling dates. Each acquired case has a sequence.
The returned guide borrows the buffers until their next use.
"""
function graft_guide(m, events::Events{SIR}, network::TransmissionNetwork, sm::JC69abs, i::Int,
                     buffers=nothing)
    f = _graft_forest(events, m.event_observations, network, i)
    n = length(f.dates)
    weights = [_graft_weights(sm.λ, p == 0 ? 0.0 : f.dates[v] - f.dates[p])
               for (v, p) in enumerate(f.parents)]
    buffers === nothing && (buffers = _graft_buffers(events, m.event_observations))
    (; inside, to_parent, before_edge, after_timeline) = buffers
    size(inside) == size(to_parent) == size(before_edge) == (4, f.sites, n) &&
        size(after_timeline) == (4, f.sites, length(f.timelines)) ||
        throw(DimensionMismatch("Graft buffers do not match this tree and alignment"))

    # Inside messages include the local observation and both outgoing branches.
    # Normalization is per site. The score below cancels the background scales.
    for v in n:-1:1
        left, right = f.children[v]
        for s in 1:f.sites
            value = _graft_sample(_GRAFT_ONES, f.samples[v], s)
            left == 0 || (value = map(*, value, _graft_column(to_parent, s, left)))
            right == 0 || (value = map(*, value, _graft_column(to_parent, s, right)))
            value = _graft_normalize(value)
            _graft_set!(inside, s, v, value)
            _graft_set!(to_parent, s, v, _graft_mix(value, weights[v]))
        end
    end

    # Before-edge messages include the local observation and the other outgoing
    # branch. Only the main tree needs these messages.
    for v in 1:n
        f.background[v] || continue
        left, right = f.children[v]
        left == 0 && continue
        for s in 1:f.sites
            prior = v == 1 ? _GRAFT_UNIFORM : _graft_mix(_graft_column(before_edge, s, v), weights[v])
            value = _graft_sample(prior, f.samples[v], s)
            past = right == 0 ? value : map(*, value, _graft_column(to_parent, s, right))
            _graft_set!(before_edge, s, left, _graft_normalize(past))
            if right != 0
                past = map(*, value, _graft_column(to_parent, s, left))
                _graft_set!(before_edge, s, right, _graft_normalize(past))
            end
        end
    end
    for (j, line) in enumerate(f.timelines)
        isempty(line) && continue
        v = last(line)
        for s in 1:f.sites
            prior = v == 1 ? _GRAFT_UNIFORM : _graft_mix(_graft_column(before_edge, s, v), weights[v])
            posterior = _graft_normalize(map(*, prior, _graft_column(inside, s, v)))
            _graft_set!(after_timeline, s, j, posterior)
        end
    end
    return GraftGuide(f.dates, f.timelines, inside, before_edge, after_timeline, f.focal, sm.λ)
end

"""
    graft_score(guide, j, t)

Score the sequence likelihood of attaching the pruned recipient to j at t, up
to a common additive constant. The caller determines epidemiological support.
"""
function graft_score(g::GraftGuide, j::Int, t::Float64)
    line = g.timelines[j]
    k = searchsortedlast(view(g.dates, line), t)
    k > 0 && t <= g.dates[g.focal] ||
        throw(ArgumentError("Attachment lies outside the guide's timelines"))

    past = _graft_weights(g.rate, t - g.dates[line[k]])
    if k < length(line)
        next = line[k + 1]
        future = _graft_weights(g.rate, g.dates[next] - t)
        context, column = g.before_edge, next
    else
        next = 0
        future = (0.0, 1.0)
        context, column = g.after_timeline, j
    end
    incoming = _graft_weights(g.rate, g.dates[g.focal] - t)
    score = 0.0
    for s in axes(g.inside, 2)
        a = _graft_mix(_graft_column(context, s, column), past)
        b = next == 0 ? _GRAFT_ONES : _graft_mix(_graft_column(g.inside, s, next), future)
        c = _graft_mix(_graft_column(g.inside, s, g.focal), incoming)
        background = map(*, a, b)
        total = _graft_sum(background)
        # Keep a positive proposal density even for numerically degenerate sites.
        probability = total > 0.0 ? _graft_sum(map(*, background, c)) / total : 0.25
        score += log(max(probability, floatmin(Float64)))
    end
    return score
end
