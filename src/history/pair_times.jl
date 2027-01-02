"""
    PairTimeMove(mode; width=Inf, linked=false, pair=nothing)

Move the beginnings of two hidden episodes. In a one-pass analysis use
this move in `extra_moves` with finite report windows and distinct dates.
Each moved part starts at an acquisition and extends through the first
jump into an infectious state, if reached before the episode ends.
The selected episodes must belong to different people.
Use `:translate` to shift both by the same amount. Use `:gap` to
move them in opposite directions, keeping the acquisition midpoint
fixed and allowing their order to switch. In this mode the signed gap
changes by twice the displacement of either episode.

The displacement is uniform within the follow-up and event windows,
the bounds imposed by each person's other events, and `±width`.
Metropolis–Hastings uses the interval length in each direction and the
change in the score, including observations and sequence evidence.
An exact date in either moved part prevents the pair from moving.
A shift accounts for floating-point rounding of each date and checks
that the reverse shift can restore it. Use times relative to a nearby
origin if a desired shift is tiny on the scale of the calendar.

By default both acquisitions are chosen uniformly from the hidden
paths and source assignments are redrawn where retained. With
`linked=true`, choose among all retained links. Only links connecting
two follow-up episodes of hidden people can move. Keep the pair linked,
with its direction determined by the new dates. A TNILM redraws the
remaining parents and corrects for the probability of the forced link.
With genetic evidence the earlier episode inherits the incoming source
and outside links stay fixed. The complete joint density then enters
the acceptance ratio. Include a separate source update, e.g.
[`ResampleSources`](@ref), to let the pair unlink. Use [`WithSources`](@ref)
for link selection in a conventional ILM with decomposed rates.

Set `pair=(i,j)` to pick a follow-up acquisition uniformly for each
specified person. Both need movable episodes. For `linked=true`, the two
chosen episodes must also be directly linked. A failed selection leaves
the state unchanged. Include broader moves to explore other pairs.
Use with a path move when the number of events is uncertain.
"""
struct PairTimeMove
  mode::Symbol
  width::Float64
  linked::Bool
  pair::Union{Nothing,Tuple{Int,Int}}

  function PairTimeMove(mode::Symbol; width::Real=Inf, linked::Bool=false, pair=nothing)
    mode in (:translate, :gap) || throw(ArgumentError("Choose :translate or :gap"))
    w = Float64(width)
    w > 0 || throw(ArgumentError("Use a positive pair shift width"))
    return new(mode, w, linked, _person_pair(pair))
  end
end

_move_kind(::PairTimeMove, problem) = :mh

function _move_name(move::PairTimeMove)
  links = move.linked ? ", linked=true" : ""
  pair = move.pair === nothing ? "" : ", pair=$(move.pair)"
  return "PairTimeMove(:$(move.mode)$links$pair)"
end

# Sample from all acquisitions in the hidden roster, irrespective of
# current windows or order. The same two IDs have the same probability
# after an edit, since only dates change.
function _random_acquisition_pair(rng, h, hidden)
  editable = BitSet(hidden)
  episodes = [EpisodeID(e.individual, e.id) for e in acquisitions(h) if e.individual in editable]
  n = length(episodes)
  n >= 2 || return nothing
  i, j = rand(rng, 1:n), rand(rng, 1:(n - 1))
  j >= i && (j += 1)
  return episodes[i], episodes[j]
end

# Fix signs by roster identity even after the two acquisitions cross.
# Move the latent prefix with its acquisition so a small latent period
# does not force a similarly small change in the acquisition date.
function _pair_time_direction(h, pair, mode)
  a, b = pair
  a.individual > b.individual && ((a, b) = (b, a))
  direction = Dict{Int,Int}()
  for (episode, sign) in ((a, 1), (b, mode === :gap ? -1 : 1))
    moving = false
    for e in events_for(h, episode.individual)
      edge = transition(h.graph, e.transition)
      moving && (edge.acquisition || !(edge.to in h.graph.episode_states)) && break
      moving |= e.id == episode.id
      moving || continue
      direction[e.id] = sign
      edge.to in h.graph.infectious && break
    end
  end
  return direction
end

function _pair_time_bounds(problem, h, pair, direction, width)
  lower, upper = -width, width
  for episode in pair
    previous_time, previous_sign = h.window[1], 0
    for e in events_for(h, episode.individual)
      sign = get(direction, e.id, 0)
      if sign != 0
        lo, hi = _event_time_bounds(problem, h, e)
        l, r = sign * (lo - e.time), sign * (hi - e.time)
        lower, upper = max(lower, min(l, r)), min(upper, max(l, r))
      end
      # The current within-person order must also hold after displacement.
      if sign > previous_sign
        lower = max(lower, previous_time - e.time)
      elseif sign < previous_sign
        upper = min(upper, e.time - previous_time)
      end
      previous_time, previous_sign = e.time, sign
    end
  end
  return lower, upper
end

function _pair_time_history(h, direction, displacement, rng=nothing)
  return _shifted_history(h, id -> get(direction, id, 0), displacement, rng)
end

function _draw_pair_times(rng, move, problem, h, pair)
  direction = _pair_time_direction(h, pair, move.mode)
  bounds = path -> _pair_time_bounds(problem, path, pair, direction, move.width)
  return _draw_shift(rng, h, bounds, d -> _pair_time_history(h, direction, d, rng))
end

function _pair_link_log(m, h, p, link)
  states = copy(h.initial)
  active = zeros(Int, length(states))
  for e in h
    if e.id == link.child.id
      logs = _source_logs(m, getproperty(m.rates, e.transition), p,
                          states, active, e.individual, _period(m, e.time))
      for (source, logprob) in logs
        source === link.source && return logprob
      end
      break
    end
    _time_advance!(states, active, m.graph, e)
  end
  return -Inf
end

function _accept_linked_pair(rng, problem, draw, work, pair, link, proposed, correction)
  forced = _pair_link(proposed, pair)
  if problem.model isa EpidemicModel{PhyloILM}
    # Redrawing unrelated parents can break strong genetic matches.
    # Flip only this pair when the dates cross. The inverse selects
    # the same marked edge among the same number of acquisitions.
    # No source terms cancel. Reject any newly unsupported outside link.
    links = forced === link ? draw.sources : _reverse_incoming(draw.sources,link)
    return _accept_edit(rng,work,problem,draw,proposed,links,correction)
  end
  change = _propose_edit(work, problem, draw, proposed)
  change === nothing && return _infeasible(work, draw)
  m, p = problem.model, draw.parameters
  old_link = _pair_link_log(m, draw.history, p, link)
  isfinite(old_link) || return _infeasible(work, draw)
  new = _try_draw_sources(rng, m, proposed, p, (forced,))
  new === nothing && return _infeasible(work, draw)
  score = _with_source(change.score,new.term)
  isfinite(sum(score)) || return _infeasible(work, draw)
  # Both selection rules give the same probability in either direction.
  # The forced link guarantees that the reverse choice is present. The free links' proposal terms cancel their
  # target factors, leaving the probability of the marked link.
  ratio = change.epidemic + change.observation + correction +
          (new.retained_term - old_link)
  log(rand(rng)) < ratio || return _rejected(work, draw)
  return _accepted(work, HistoryDraw(proposed, p, new.links, score))
end

function apply_move(rng, move::PairTimeMove, problem, draw, work)
  h = draw.history
  link = nothing
  if move.linked
    links = _joint_links(draw)
    link = _select_link(rng, h, links, move.pair)
    link === nothing && return _infeasible(work, draw)
    source = link.source
    (source === nothing || source.id == 0) && return _infeasible(work, draw)
    pair = (link.child, source)
  else
    pair = move.pair === nothing ? _random_acquisition_pair(rng, h, problem.hidden) :
                                   _person_episodes(rng, h, move.pair)
    pair === nothing && return _infeasible(work, draw)
  end
  pair[1].individual != pair[2].individual &&
    _editable_episodes(problem, pair) || return _infeasible(work, draw)
  proposed, correction = _draw_pair_times(rng, move, problem, h, pair)
  proposed === nothing && return _infeasible(work, draw)
  if move.linked
    return _accept_linked_pair(rng, problem, draw, work, pair, link, proposed, correction)
  end
  return _path_accept(rng, work, problem, draw, proposed, correction)
end
