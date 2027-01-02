"""
    EventTimeGibbs()

Choose one event of a hidden person and draw its time conditional on the
other events, its transition label, parameters and any retained sources.
The proposal integrates the piecewise exponential epidemic density and
scheduled visit probabilities over the feasible time intervals. It is a
Gibbs update with these terms alone under either fixed follow-up or
first-jump conditioning. Other observation laws and genetic evidence enter
a Metropolis–Hastings correction. Exact dates stay fixed. Use with moves
that can change event counts when needed.
"""
struct EventTimeGibbs end

_move_kind(::EventTimeGibbs, problem) =
  problem.model isa EpidemicModel{PhyloILM} ||
  any(!(law isa VisitSchedule) for (law, _) in _observations(problem.law, problem.data)) ?
  :mh : :gibbs

_date_support(law, data, h, e, limits) = limits

function _conditional_time_bounds(problem, h, e)
  lower, upper = _date_support(problem.law, problem.data, h, e, _event_time_bounds(problem, h, e))
  lower, upper = _duration_bounds(problem, h, e, lower, upper)
  for other in events_for(h, e.individual)
    other.id == e.id && continue
    if other.time < e.time
      lower = max(lower, other.time)
    else
      upper = min(upper, other.time)
      break
    end
  end
  return lower, upper
end

function _time_visits(problem, e, edge, p, lower, upper)
  visits = Dict{Float64,Tuple{Float64,Float64}}()
  for (law, data) in _observations(problem.law, problem.data)
    law isa VisitSchedule || continue
    for (k, (i, time)) in enumerate(law.visits)
      i == e.individual && lower <= time < upper || continue
      t = _time_key(time)
      before, after = get(visits, t, (0.0, 0.0))
      before += _visit_logprob(law, data, k, edge.from, p)
      after += _visit_logprob(law, data, k, edge.to, p)
      visits[t] = (before, after)
    end
  end
  return visits
end

function _time_advance!(states, active, graph, e)
  edge = transition(graph, e.transition)
  i = e.individual
  states[i] = edge.to
  edge.acquisition && (active[i] = e.id)
  return nothing
end

function _time_jump(work, m, p, e, active, parents, period, first_jump)
  e === nothing && return 0.0
  edge = transition(m.graph, e.transition)
  i = e.individual
  work.states[i] === edge.from || return -Inf
  r = getproperty(m.rates, e.transition)
  if first_jump
    total = _rates!(work, m, p, period)
    rate = _jump_rate(work, i, m.graph.index[e.transition])
    rate > 0 || return -Inf
    factor = _first_jump(rate, total)
  else
    mass = _source_sum(r, m, p, work.states, period)
    rate = _hazard(r, m, p, i, work.states, period, mass, nothing)
    rate > 0 || return -Inf
    factor = log(rate)
  end
  if edge.acquisition && (parents !== nothing || m.tnprior !== nothing)
    child = EpisodeID(i, e.id)
    options = _source_logs(m, r, p, work.states, active, i, period)
    isempty(options) && return -Inf
    if parents !== nothing
      for (parent, logprob) in options
        parent === parents[child] && return factor + logprob
      end
      return -Inf
    end
  end
  return factor
end

# Only exits involving i can change in a local model. At either end
# of follow-up conditioned on the first event just one side contributes survival, so include
# the entire roster there and for callbacks with unknown dependencies.
# Keep pair and external terms separate until after taking differences.
function _time_exits(slope, m, p, states, period, i, table, sign)
  for (k, r) in enumerate(values(m.rates))
    from = m.graph.transitions[k].from
    if table === nothing
      for j in eachindex(states)
        states[j] === from || continue
        slope = _add_exit(slope, m, p, states, period, r, j, sign)
      end
    else
      slope = _changed_exits(slope, m, p, states, (i,), period, from, r, table.reverse[k], sign)
    end
  end
  return slope
end

# A change of order can change which end of follow-up conditioned on the first event has a
# waiting-time contribution. Evaluate both sides on the same interval.
function _time_slope!(states, m, p, period, i, edge, table, first_jump, last_jump, width)
  affected = first_jump || last_jump ? nothing : table
  function difference(total)
    states[i] = edge.from
    before = first_jump ? total : _time_exits(total, m, p, states, period, i, affected, -1.0)
    states[i] = edge.to
    slope = last_jump ? before : _time_exits(before, m, p, states, period, i, affected, 1.0)
    return before, slope
  end
  before, slope = difference(_RateSum())
  # Even the compensation can lose a third, much smaller term. On
  # extreme scales form the difference before converting to Float64.
  scale = max(abs(_value(before)), abs(_value(slope))) * width
  isfinite(scale) && !_wide_replay(scale) && return slope
  exact = last(difference(zero(_ExactRate)))
  main = Float64(exact)
  isfinite(main) || throw(DomainError(exact, "The change in total exit rate must be finite"))
  return _RateSum(main, Float64(exact - _ExactRate(main)))
end

# Within the selected person's adjacent events, its state is the only
# difference between placing the event on the left or on the right of a
# fixed date. Scan those two histories together. A fixed event's hazard or
# parent probability can change between them, even if it involves neither
# the selected person nor the selected person's episode.
function _time_pieces(problem, draw, work, e, lower, upper)
  m, h, p = problem.model, draw.history, draw.parameters
  edge = transition(m.graph, e.transition)
  i = e.individual
  visits = _time_visits(problem, e, edge, p, lower, upper)
  parents = draw.sources === nothing ? nothing :
            Dict(link.child => link.source for link in draw.sources)
  fixed = Dict{Float64,Event}()
  crossed = 0
  _reset!(work, m)
  states, active = work.states, zeros(Int, length(work.states))
  for other in h
    other.time >= upper && break
    other.id == e.id && continue
    if other.time <= lower
      crossed += 1
      _time_advance!(states, active, m.graph, other)
    else
      fixed[_time_key(other.time)] = other
    end
  end
  original_episode = active[i]
  new_episode = edge.acquisition ? e.id : original_episode
  lower, upper = _time_key(lower), _time_key(upper)
  knots = [lower, upper]
  append!(knots, keys(fixed))
  append!(knots, keys(visits))
  append!(knots, (_time_key(t) for t in m.changes if lower < t < upper))
  sort!(unique!(knots))

  table = _configure!(work.updates, m)
  pieces = _TimePiece[]
  period = _period(m, lower)
  for k in 1:length(knots)-1
    left, right = knots[k], knots[k+1]
    next_period = _period(m, right)
    fixed_event = get(fixed, right, nothing)
    visit_before, visit_after = get(visits, right, (0.0, 0.0))
    # Under first-jump conditioning, neither the wait to the first
    # jump nor survival after the last belongs to the target. The
    # normalization follows whichever jump is first in this ordering.
    first_jump = m.conditioning === :first_event && crossed == 0
    last_jump = m.conditioning === :first_event && crossed == length(h) - 1
    states[i], active[i] = edge.from, original_episode
    jump = _time_jump(work, m, p, e, active, parents, period, first_jump)
    before = _time_jump(work, m, p, fixed_event, active, parents, next_period, first_jump)

    slope = _time_slope!(states, m, p, period, i, edge, table, first_jump, last_jump, right - left)
    active[i] = new_episode
    after = _time_jump(work, m, p, fixed_event, active, parents, next_period, false)
    push!(pieces, _TimePiece(left, right, slope, jump,
                            before + visit_before, after + visit_after))
    if fixed_event !== nothing
      _time_advance!(states, active, m.graph, fixed_event)
      crossed += 1
    end
    period = next_period
  end
  # A visit at the lower boundary sees the pre-event state throughout
  # the proposed time domain. Its probability is constant, or zero.
  lower_visit, _ = get(visits, lower, (0.0, 0.0))
  return isfinite(lower_visit) ? pieces : _TimePiece[]
end

# Up to a constant, the log density in a piece is the cumulative
# difference of survival integrals, the jump factors before and after
# the insertion, and the inserted jump's own factor. Accumulate the
# pre- and post-insertion factors separately so support can have gaps.
function _time_segments(pieces)
  suffix = zeros(length(pieces) + 1)
  for k in reverse(eachindex(pieces))
    suffix[k] = suffix[k+1] + pieces[k].after
  end
  segments = _TimeSegment[]
  prefix, exposure = 0.0, _RateSum()
  for (k, piece) in enumerate(pieces)
    factors = prefix + suffix[k] + piece.jump
    next_exposure = _add_segment!(segments, piece.left, piece.right, piece.slope, exposure, factors)
    next_exposure === nothing && return _wide_time_segments(pieces, suffix)
    prefix += piece.before
    exposure = next_exposure
  end
  return segments
end

function apply_move(rng, ::EventTimeGibbs, problem, draw, work)
  h = draw.history
  h.ties === :reject || throw(ArgumentError("EventTimeGibbs requires an untied history"))
  hidden = Set(problem.hidden)
  # Keep event selection independent of its current feasible mass.
  events = [e for e in h if e.individual in hidden]
  isempty(events) && return _infeasible(work, draw)
  e = rand(rng, events)
  lower, upper = _conditional_time_bounds(problem, h, e)
  lower < upper || return _infeasible(work, draw)
  pieces = _time_pieces(problem, draw, work, e, lower, upper)
  time = _draw_conditional_time(rng, _time_segments(pieces))
  (time === nothing || time == e.time) && return _infeasible(work, draw)
  proposed = _rescore(work, problem, draw, _retime(h, Retime(e, time)))
  proposed === nothing && return _infeasible(work, draw)
  if _move_kind(EventTimeGibbs(), problem) === :mh
    ratio = _genetic_difference(problem, proposed.score.genetic, draw.score.genetic)
    ratio += _observation_difference(problem, h, draw.parameters, proposed.history,
                                     proposed.parameters; skip_visits=true)
    log(rand(rng)) < ratio || return _rejected(work, draw)
  end
  return _accepted(work, proposed)
end
