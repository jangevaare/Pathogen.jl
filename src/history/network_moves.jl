"""
    LinkedShift([width=Inf]; descendants=false)

Select an acquisition uniformly from the retained links. If it has a
parent that also acquired infection during follow-up, translate both
episode paths by a common displacement. An episode path runs from its
acquisition to just before its next acquisition, if any.
With `descendants=true`, move that parent and all its descendants in
the transmission network. This preserves a group of short transmission
intervals without having to change the incoming link. Transmission
links keep their episode IDs. Sequence samples retain their collection
dates and are assigned to episodes on the updated paths. All translated
events must belong to hidden people.

The displacement is uniform after truncation by the process window,
event windows, within-person order, and the optional positive `width`
in either direction. Metropolis–Hastings accounts for the two truncated
interval lengths and rescoring all data and links.
"""
struct LinkedShift
  width::Float64
  descendants::Bool
  function LinkedShift(width::Real=Inf; descendants::Bool=false)
    width > 0 || throw(ArgumentError("Use a positive linked shift width"))
    return new(width, descendants)
  end
end

_move_name(m::LinkedShift) = m.descendants ? "LinkedShift(descendants=true)" : "LinkedShift"

"""
    ReverseTransmission(; pair=nothing)

Select a retained acquisition uniformly. Exchange its acquisition time
with its parent's time and translate each episode path by the same
amount as its acquisition. The former child inherits the incoming link
and the former parent's children acquired strictly between the two dates.
All other links stay in place. Both episodes must have acquired infection
during follow-up and belong to hidden people. Invalid paths, links, or
observations reject the proposal. A swap that cannot restore the original
dates in floating-point arithmetic also fails.

The related swap in BadTrIP selects the parent's first recipient
([De Maio et al., 2018, proposal 4](https://doi.org/10.1371/journal.pcbi.1006117)).
Here a later recipient can also become the parent.

Set `pair=(i,j)` to focus on a question about two specific people.
Select one follow-up acquisition uniformly for each person. If either
is absent or the two selected episodes are not directly linked, leave
the state unchanged. Keep a separate move for the rest of the network.
"""
struct ReverseTransmission
  pair::Union{Nothing,Tuple{Int,Int}}
  ReverseTransmission(; pair=nothing) = new(_person_pair(pair))
end

function _person_pair(pair)
  pair === nothing && return nothing
  pair isa Tuple{Integer,Integer} && pair[1] != pair[2] && minimum(pair) > 0 ||
    throw(ArgumentError("Supply two different positive roster indices in pair=(i,j)"))
  return minmax(Int(pair[1]), Int(pair[2]))
end

_move_name(move::ReverseTransmission) = move.pair === nothing ?
  "ReverseTransmission" : "ReverseTransmission(pair=$(move.pair))"

# Select from all the acquisitions for each named person, before
# checking the direction or presence of a link. Moving dates and
# reversing links preserve both counts, including after reinfection.
function _person_episodes(rng, h, people)
  last(people) <= individuals(h) || throw(ArgumentError("Pair index outside the roster"))
  pair = map(people) do i
    candidates = [EpisodeID(i, e.id) for e in acquisitions(h, i)]
    isempty(candidates) && return nothing
    return length(candidates) == 1 ? first(candidates) : rand(rng, candidates)
  end
  return nothing in pair ? nothing : pair
end

function _pair_link(h, pair)
  for e in h
    e.id == pair[1].id && return Transmission(pair[2], pair[1])
    e.id == pair[2].id && return Transmission(pair[1], pair[2])
  end
  error("Missing acquisition for a selected pair")
end

function _select_link(rng, h, links, people)
  if people === nothing
    return isempty(links) ? nothing : rand(rng, links)
  end
  pair = _person_episodes(rng, h, people)
  pair === nothing && return nothing
  link = _pair_link(h, pair)
  return link in links ? link : nothing
end

"""
    SubtreeMove(; width=0.0)

Select the root of a transmission subtree uniformly among acquisitions
during follow-up. Propose a different eligible parent outside the
subtree, including external pressure where supported. With positive
`width`, first translate all the subtree's episode paths by a common
displacement as in [`LinkedShift`](@ref). A width of `Inf` uses the
whole truncated interval. All translated events must belong to hidden
people. The correction includes the candidate parent counts, both
displacement interval lengths, and the complete target density.

[Montazeri et al. (2020, move 1)](https://doi.org/10.1515/sagmb-2019-0026)
describe pruning and regrafting a transmission subtree at fixed dates.
Use `width=0` to keep dates fixed here.
"""
struct SubtreeMove
  width::Float64
  function SubtreeMove(; width::Real=0.0)
    width >= 0 || throw(ArgumentError("Use a nonnegative subtree shift width"))
    return new(width)
  end
end

_move_kind(::Union{LinkedShift,ReverseTransmission,SubtreeMove}, problem) = :mh

function _joint_links(draw)
  draw.sources === nothing &&
    throw(ArgumentError("This move requires episode links. Use a TNILM, PhyloILM or WithSources."))
  return draw.sources
end

# Episode paths partition the jumps by most recent acquisition, so the
# same selected IDs refer to the same blocks in the reverse proposal.
function _episode_events(h, episodes)
  active = zeros(Int, individuals(h))
  selected = Dict{Int,EpisodeID}()
  for e in h
    i = e.individual
    if transition(h.graph, e.transition).acquisition
      active[i] = e.id
    end
    episode = EpisodeID(i, active[i])
    episode in episodes && (selected[e.id] = episode)
  end
  return selected
end

function _editable_episodes(problem, episodes)
  hidden = Set(problem.hidden)
  return all(e -> e.individual in hidden, episodes)
end

function _time_rewrite(h, dates)
  # The reverse move must be able to restore the original times.
  # A tie outside the translated group can be left undisturbed.
  if h.ties === :course
    for k in 2:length(h)
      a, b = h.events[k-1], h.events[k]
      if a.time == b.time && (haskey(dates, a.id) || haskey(dates, b.id))
        return nothing
      end
    end
  end
  previous = fill(h.window[1], individuals(h))
  previous_changed = falses(individuals(h))
  occupied = Set(_time_key(e.time) for e in h if !haskey(dates, e.id))
  for e in h
    t = get(dates, e.id, e.time)
    changed = haskey(dates, e.id)
    i = e.individual
    if changed || previous_changed[i]
      h.window[1] < t <= h.window[2] && previous[i] < t || return nothing
    end
    if changed
      key = _time_key(t)
      key in occupied && return nothing
      push!(occupied, key)
    end
    previous[i], previous_changed[i] = t, changed
  end
  return _edited_history(h, dates, Dict{Int,Vector{Event}}())
end

function _translation_bounds(problem, h, selected, width)
  lower, upper = -width, width
  previous = fill(h.window[1], individuals(h))
  previous_moved = falses(individuals(h))
  for e in h
    i = e.individual
    moved = haskey(selected, e.id)
    if moved
      lo, hi = _event_time_bounds(problem, h, e)
      lower, upper = max(lower, lo - e.time), min(upper, hi - e.time)
      if !previous_moved[i]
        lower = max(lower, previous[i] - e.time)
      end
    elseif previous_moved[i]
      upper = min(upper, e.time - previous[i])
    end
    previous[i], previous_moved[i] = e.time, moved
  end
  return lower, upper
end

# A Float64 date stands for the interval of real times rounding to it.
# At a power of two the two halves need not have the same width.
_time_offsets(x) = ((prevfloat(x)-x)/2, (nextfloat(x)-x)/2)

# TwoSum recovers the low part of the displacement before adding u.
# Return both the rounded destination and its offset for the inverse.
function _move_date(x, d, u)
  s = x + d
  b = s - x
  low = (x - (s-b)) + (d-b)
  r = low + u
  y = s + r
  return y, (s-y) + r
end

# Lift each stored date to a uniform point in its rounding interval.
# The interval width in the probability of the stored date cancels
# the offset density. Translation then has unit Jacobian. Requiring
# y-d == x without the offset can favour dates of coarser precision.
function _translated_date(rng, x, d)
  l, r = _time_offsets(x)
  isfinite(r-l) || return nothing
  u = rng === nothing ? 0.0 : l + (r-l)*rand(rng)
  l < u < r || return nothing
  y, v = _move_date(x, d, u)
  isfinite(y) && isapprox(y-x,d) && y != x || return nothing
  a, b = _time_offsets(y)
  isfinite(b-a) && a < v < b || return nothing
  back, w = _move_date(y, -d, v)
  back == x && l < w < r || return nothing
  return y
end

function _shifted_history(h, direction, displacement, rng)
  dates = Dict{Int,Float64}()
  geometry = Tuple{Float64,Float64}[]
  for e in h
    sign = direction(e.id)
    sign == 0 && continue
    t = _translated_date(rng,e.time,sign*displacement)
    t === nothing && return nothing
    push!(geometry, (sign * e.time, sign * t))
    dates[e.id] = t
  end
  # In signed coordinates the operations translate all dates along
  # the same line. Its adjacent spacings determine every fixed gap
  # (and for opposite signs, twice the midpoint). Compare these on
  # their own scale, allowing ordinary floating-point roundoff.
  sort!(geometry)
  for i in 2:length(geometry)
    x, y = geometry[i-1]
    u, v = geometry[i]
    isapprox(u-x, v-y) || return nothing
  end
  return _time_rewrite(h, dates)
end

function _translated_history(h, selected, shift, rng=nothing)
  return _shifted_history(h, id -> haskey(selected, id) ? 1 : 0, shift, rng)
end

# The remaining feasibility checks can reject parts of this structural
# interval. They are applied after sampling, so its full width enters q.
function _draw_shift(rng, h, bounds, shift)
  lo, hi = bounds(h)
  width = hi - lo
  lo < 0.0 < hi && isfinite(width) || return nothing, 0.0
  displacement = lo + rand(rng) * width
  lo < displacement < hi || return nothing, 0.0
  proposed = shift(displacement)
  proposed === nothing && return nothing, 0.0
  # Rounding can put a date exactly on a bound. The reverse kernel
  # must be able both to start there and to draw the inverse shift.
  a, b = bounds(proposed)
  a < 0.0 < b && a < -displacement < b && isfinite(b - a) || return nothing, 0.0
  return proposed, log(width) - log(b - a)
end

function _draw_translation(rng, problem, h, selected, width)
  bounds = path -> _translation_bounds(problem, path, selected, width)
  return _draw_shift(rng, h, bounds, d -> _translated_history(h, selected, d, rng))
end

function apply_move(rng, move::LinkedShift, problem, draw, work)
  links = _joint_links(draw)
  isempty(links) && return _infeasible(work, draw)
  link = rand(rng, links)
  parent = link.source
  (parent === nothing || parent.id == 0) && return _infeasible(work, draw)
  # Sampling a link weights each parent by its number of children.
  # A translation keeps the links fixed, so this weight cancels.
  episodes = move.descendants ? _transmission_subtree(links, parent) : (parent, link.child)
  _editable_episodes(problem, episodes) || return _infeasible(work, draw)
  h = draw.history
  selected = _episode_events(h, episodes)
  proposed, correction = _draw_translation(rng, problem, h, selected, move.width)
  proposed === nothing && return _infeasible(work, draw)
  return _accept_edit(rng, work, problem, draw, proposed, links, correction)
end

# Replace G → A → B by G → B → A. G may be an external introduction.
# Exchanging the same two slots again restores the incoming links.
function _reverse_incoming(links, link)
  parent = link.source
  i = findfirst(other -> other.child === parent, links)
  j = findfirst(other -> other.child === link.child, links)
  revised = copy(links)
  revised[i] = Transmission(link.child, links[i].source)
  revised[j] = Transmission(parent, link.child)
  return revised
end

function _reverse_episodes(h, links, link, selected)
  daughter, parent = link.child, link.source
  times = Dict(e.id => e.time for e in acquisitions(h))
  early, late = times[parent.id], times[daughter.id]
  early < late || return nothing, links
  dates = Dict{Int,Float64}()
  for e in h
    episode = get(selected, e.id, nothing)
    episode === parent || episode === daughter || continue
    from, to = episode === parent ? (early,late) : (late,early)
    offset = e.time - from
    date = to + offset
    # This swap is deterministic. Its inverse must recover even a
    # tightly constrained onset after moving to a distant date.
    isfinite(date) && from + (date - to) == e.time &&
      isapprox(date - to, offset) || return nothing, links
    dates[e.id] = date
  end
  proposed = _time_rewrite(h, dates)
  proposed === nothing && return nothing, links
  reassigned = _reverse_incoming(links, link)
  for (k,other) in enumerate(links)
    if other.source === parent && early < times[other.child.id] < late
      reassigned[k] = Transmission(other.child, daughter)
    end
  end
  return proposed, reassigned
end

function apply_move(rng, move::ReverseTransmission, problem, draw, work)
  links = _joint_links(draw)
  link = _select_link(rng, draw.history, links, move.pair)
  link === nothing && return _infeasible(work, draw)
  parent = link.source
  (parent === nothing || parent.id == 0) && return _infeasible(work, draw)
  episodes = (parent, link.child)
  _editable_episodes(problem, episodes) || return _infeasible(work, draw)
  h = draw.history
  selected = _episode_events(h, episodes)
  proposed, revised = _reverse_episodes(h, links, link, selected)
  proposed === nothing && return _infeasible(work, draw)
  # Choosing the old parent as the new child undoes the proposal. Swapping
  # the two acquisition dates in acquisition-plus-offset coordinates has
  # unit absolute Jacobian. Both selection rules use unchanged counts.
  return _accept_edit(rng, work, problem, draw, proposed, revised, 0.0)
end

function _transmission_subtree(links, root)
  children = Dict{EpisodeID,Vector{EpisodeID}}()
  for link in links
    link.source === nothing && continue
    push!(get!(() -> EpisodeID[], children, link.source), link.child)
  end
  stack, subtree = [root], Set([root])
  while !isempty(stack)
    node = pop!(stack)
    haskey(children, node) || continue
    for child in children[node]
      child in subtree && continue
      push!(subtree, child)
      push!(stack, child)
    end
  end
  return subtree
end

function _subtree_parents(m, h, p, root, subtree, current)
  states = copy(h.initial)
  active = zeros(Int, length(states))
  parents = Union{Nothing,EpisodeID}[]
  for e in h
    if e.id == root.id
      period = _period(m, e.time)
      rates = getproperty(m.rates, e.transition)
      logs = _source_logs(m, rates, p, states, active, e.individual, period)
      for (candidate, _) in logs
        candidate === current || candidate in subtree || push!(parents, candidate)
      end
      break
    end
    _time_advance!(states, active, m.graph, e)
  end
  return parents
end

function apply_move(rng, move::SubtreeMove, problem, draw, work)
  links = _joint_links(draw)
  isempty(links) && return _infeasible(work, draw)
  index = rand(rng, eachindex(links))
  link = links[index]
  root = link.child
  subtree = _transmission_subtree(links, root)
  h = draw.history
  proposed, correction = h, 0.0
  if move.width > 0
    _editable_episodes(problem, subtree) || return _infeasible(work, draw)
    selected = _episode_events(h, subtree)
    proposed, correction = _draw_translation(rng, problem, h, selected, move.width)
    proposed === nothing && return _infeasible(work, draw)
  end
  m, p = problem.model, draw.parameters
  options = _subtree_parents(m, proposed, p, root, subtree, link.source)
  isempty(options) && return _infeasible(work, draw)
  parent = rand(rng, options)
  reverse_options = _subtree_parents(m, h, p, root, subtree, parent)
  link.source in reverse_options || return _infeasible(work, draw)
  state = EpidemicState(proposed, links, p)
  revised = _stage(state, (Reattach(root,parent),))
  correction += log(length(options)) - log(length(reverse_options))
  return _accept_edit(rng, work, problem, draw, revised, correction)
end
