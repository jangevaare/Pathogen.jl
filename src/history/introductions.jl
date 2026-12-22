"""
    JointIntroductions(; pair=nothing, episodes=nothing)

Choose two acquisitions uniformly among pairs with a common source episode,
including pairs of external introductions. Replace a shared local source by
two external introductions, or replace two introductions by a single source
episode chosen uniformly from the local sources eligible for both acquisitions.
The proposal needs support in both directions. Metropolis–Hastings accounts
for the numbers of pairs and eligible common sources, and scores the full
target including sequence evidence. Use with a source update such as
[`ResampleSources`](@ref) to explore other changes to the links.

Set `pair=(i,j)` to select one follow-up acquisition uniformly for each named
person, then check for a common source. Set `episodes=(k,l)` to select the
`k`th follow-up acquisition of `i` and the `l`th of `j`. With distinct episode
numbers, both acquisitions can belong to the same person. A missing acquisition
or a failed support check leaves the state as it was. The move requires retained
episode links and works with fixed acquisition dates.
"""
struct JointIntroductions
  pair::Union{Nothing,Tuple{Int,Int}}
  episodes::Union{Nothing,Tuple{Int,Int}}

  function JointIntroductions(; pair=nothing, episodes=nothing)
    episodes === nothing && return new(_person_pair(pair), nothing)
    episodes isa Tuple{Integer,Integer} && minimum(episodes) > 0 ||
      throw(ArgumentError("Supply two positive acquisition ordinals in episodes=(k,l)"))
    pair isa Tuple{Integer,Integer} || throw(ArgumentError("Episodes require pair=(i,j)"))
    k, l = Int.(episodes)
    i, j = pair
    if i == j
      i > 0 && k != l || throw(ArgumentError("Choose distinct acquisitions of the same person"))
      return new((Int(i), Int(i)), minmax(k, l))
    end
    return new(_person_pair(pair), i < j ? (k,l) : (l,k))
  end
end

"""
    ChangeSharedSource((i,j); episodes=(1,1))

Propose one local parent for two acquisitions that already share a
local parent. Choose uniformly among the episodes infectious and
supported at both acquisition times, including the current parent.
The same set is available in reverse. Accept using the full target
ratio, including source probabilities and any sequence evidence.

Use this Metropolis step when testing all pairs of possible parents
with [`ResampleSources`](@ref) would be expensive. It needs at most
one proposed genealogy. Keep other updates that can split the pair
or change whether the infections came from outside. Missing episodes,
different parents and introductions leave this step with no proposal.

By default the move considers each person's first acquisition during
follow-up. Use `episodes=(k,l)` to specify the acquisition numbers.
The two acquisitions can belong to the same person.
"""
struct ChangeSharedSource
  pair::Tuple{Int,Int}
  episodes::Tuple{Int,Int}
  function ChangeSharedSource(pair::Tuple{Integer,Integer}; episodes=(1,1))
    episodes === nothing && throw(ArgumentError("Give two acquisition numbers"))
    selection = JointIntroductions(pair=pair,episodes=episodes)
    return new(selection.pair,selection.episodes)
  end
end

_move_kind(::Union{JointIntroductions,ChangeSharedSource}, problem) = :mh
_move_name(move::ChangeSharedSource) = "ChangeSharedSource($(move.pair), episodes=$(move.episodes))"

function _move_name(move::JointIntroductions)
  move.pair === nothing && return "JointIntroductions"
  episodes = move.episodes === nothing ? "" : ", episodes=$(move.episodes)"
  return "JointIntroductions(pair=$(move.pair)$episodes)"
end

# Count each pair at its second position in the link vector. Sampling the
# resulting rank needs linear storage even if all acquisitions are external.
function _introduction_pair(rng, links)
  counts = Dict{_Source,Int}()
  previous = zeros(Int, length(links))
  total = 0
  for (j, link) in enumerate(links)
    n = get(counts, link.source, 0)
    previous[j] = n
    total += n
    counts[link.source] = n + 1
  end
  total == 0 && return nothing
  rank = rand(rng, 1:total)
  for (j, n) in enumerate(previous)
    if rank <= n
      for i in 1:(j-1)
        links[i].source === links[j].source || continue
        rank -= 1
        rank == 0 && return (i, j, counts, total)
      end
    end
    rank -= n
  end
  error("Unable to select a pair of acquisitions")
end

function _introduction_episodes(rng, move, h)
  move.episodes === nothing && return _person_episodes(rng, h, move.pair)
  last(move.pair) <= individuals(h) || throw(ArgumentError("Pair index outside the roster"))
  a = _acquired_event(h, move.pair[1], move.episodes[1])
  b = _acquired_event(h, move.pair[2], move.episodes[2])
  (a === nothing || b === nothing) && return nothing
  return EpisodeID(a.individual, a.id), EpisodeID(b.individual, b.id)
end

# Eligibility is evaluated before each acquisition. Intersect by episode ID
# because a person may be infectious during both acquisitions in two episodes.
function _introduction_sources(m, h, p, a, b)
  states = copy(h.initial)
  active = zeros(Int, length(states))
  earlier = nothing
  for e in h
    if e.id == a.id || e.id == b.id
      rates = getproperty(m.rates, e.transition)
      logs = _source_logs(m, rates, p, states, active, e.individual, _period(m, e.time))
      if earlier === nothing
        earlier = Set{_Source}(source for (source, _) in logs)
      else
        parents = EpisodeID[source for (source, _) in logs if source !== nothing && source in earlier]
        external = nothing in earlier && any(log -> first(log) === nothing, logs)
        return external, parents
      end
    end
    _time_advance!(states, active, m.graph, e)
  end
  return false, EpisodeID[]
end

function apply_move(rng, move::Union{JointIntroductions,ChangeSharedSource}, problem, draw, work)
  links = _joint_links(draw)
  h = draw.history
  if move.pair === nothing
    selection = _introduction_pair(rng, links)
    selection === nothing && return _infeasible(work, draw)
    i, j, counts, total = selection
  else
    pair = _introduction_episodes(rng, move, h)
    pair === nothing && return _infeasible(work, draw)
    i = findfirst(link -> link.child === pair[1], links)
    j = findfirst(link -> link.child === pair[2], links)
    (i === nothing || j === nothing) && return _infeasible(work, draw)
  end
  source = links[i].source
  source === links[j].source || return _infeasible(work, draw)
  external, parents = _introduction_sources(problem.model, h, draw.parameters,
                                            links[i].child, links[j].child)
  if move isa ChangeSharedSource
    # Dates, rates and the selected recipients stay fixed. Each common
    # parent has the same proposal probability in both directions.
    length(parents) >= 2 && source in parents || return _infeasible(work, draw)
    destination = rand(rng, parents)
    destination === source && return _accepted(work, draw)
    correction = 0.0
  else
    external && !isempty(parents) || return _infeasible(work, draw)
    if source === nothing
      destination = rand(rng, parents)
      correction = log(length(parents))
    else
      source in parents || return _infeasible(work, draw)
      destination = nothing
      correction = -log(length(parents))
    end
  end
  if move.pair === nothing
    # The old group loses two members and the new group gains two.
    # Both selected acquisitions still share their source after the move.
    reverse_total = total + 2 * (get(counts, destination, 0) - counts[source] + 2)
    correction += log(total) - log(reverse_total)
  end
  revised = copy(links)
  revised[i] = Transmission(links[i].child, destination)
  revised[j] = Transmission(links[j].child, destination)
  return _accept_edit(rng, work, problem, draw, h, revised, correction)
end
