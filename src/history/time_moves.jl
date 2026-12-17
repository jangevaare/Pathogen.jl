"""
    EventTimeGibbs()

Choose one event of a hidden person and draw its time conditional on the
other events, its transition label, parameters and any retained sources.
The proposal integrates the piecewise exponential epidemic density and
scheduled visit probabilities over the feasible time intervals. It is a
Gibbs update for fixed follow-up with these terms alone. Other observation
laws and genetic evidence enter a Metropolis–Hastings correction. Exact
dates stay fixed. Use with moves that can change event counts when needed.
"""
struct EventTimeGibbs end

_move_kind(::EventTimeGibbs, problem) =
  problem.model isa EpidemicModel{PhyloILM} ||
  any(!(law isa VisitSchedule) for (law, _) in _observations(problem.law, problem.data)) ?
  :mh : :gibbs

function _conditional_time_bounds(problem, h, e)
  lower, upper = _event_time_bounds(problem, h, e)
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

# Equal signed zeros denote the same time in a history.
_time_key(t) = iszero(t) ? 0.0 : t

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

function _time_jump(work, m, p, e, active, parents, period)
  k = m.graph.index[e.transition]
  rate = _jump_rate(work, e.individual, k)
  rate > 0 || return -Inf
  if m.graph.transitions[k].acquisition && (parents !== nothing || m.tnprior !== nothing)
    child = EpisodeID(e.individual, e.id)
    options = _source_logs(m, getproperty(m.rates, e.transition), p, work.states,
                           active, e.individual, period)
    isempty(options) && return -Inf
    if parents !== nothing
      for (parent, logprob) in options
        parent === parents[child] && return log(rate) + logprob
      end
      return -Inf
    end
  end
  return log(rate)
end

function _time_boundary_jump(work, m, p, e, active, parents, period, next_period)
  e === nothing && return 0.0
  next_period == period || _rates!(work, m, p, next_period)
  return _time_jump(work, m, p, e, active, parents, next_period)
end

struct _TimePiece
  left::Float64
  right::Float64
  slope::_RateSum
  jump::Float64
  before::Float64
  after::Float64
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
  _reset!(work, m)
  states, active = work.states, zeros(Int, length(work.states))
  for other in h
    other.time >= upper && break
    other.id == e.id && continue
    if other.time <= lower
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

  pieces = _TimePiece[]
  period = 1 + searchsortedlast(m.changes, lower)
  for k in 1:length(knots)-1
    left, right = knots[k], knots[k+1]
    next_period = 1 + searchsortedlast(m.changes, right)
    fixed_event = get(fixed, right, nothing)
    visit_before, visit_after = get(visits, right, (0.0, 0.0))
    # Accumulate negative and positive rates separately. Subtracting two
    # rounded totals can erase a small difference beside a dominant rate.
    states[i], active[i] = edge.from, original_episode
    _rates!(work, m, p, period)
    slope = _RateSum()
    for rate in work.rates
      slope = _add_rate(slope, -rate)
    end
    jump = _time_jump(work, m, p, e, active, parents, period)
    before = _time_boundary_jump(work, m, p, fixed_event, active, parents, period, next_period)

    states[i], active[i] = edge.to, new_episode
    _rates!(work, m, p, period)
    for rate in work.rates
      slope = _add_rate(slope, rate)
    end
    after = _time_boundary_jump(work, m, p, fixed_event, active, parents, period, next_period)
    push!(pieces, _TimePiece(left, right, slope, jump,
                            before + visit_before, after + visit_after))
    fixed_event === nothing || _time_advance!(states, active, m.graph, fixed_event)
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
function _time_logscale(slope, width)
  z = abs(slope) * width
  return z <= eps(Float64) ? log(width) : log(-expm1(-z)) - log(abs(slope))
end

function _time_segments(pieces)
  suffix = zeros(length(pieces) + 1)
  for k in reverse(eachindex(pieces))
    suffix[k] = suffix[k+1] + pieces[k].after
  end
  segments = _SIRSegment[]
  prefix, exposure = 0.0, _RateSum()
  for (k, piece) in enumerate(pieces)
    width = piece.right - piece.left
    slope = piece.slope.main + piece.slope.residual
    rise = piece.slope.main * width
    error = fma(piece.slope.main, width, -rise) + piece.slope.residual * width
    next_exposure = _add_rate(_add_rate(exposure, rise), error)
    if !isfinite(next_exposure.main) || !isfinite(next_exposure.residual)
      return _wide_time_segments(pieces, suffix)
    end
    factors = prefix + suffix[k] + piece.jump
    if isfinite(factors)
      peak = slope > 0 ? next_exposure : exposure
      mass = _add_rate(_add_rate(peak, factors), _time_logscale(slope, width))
      push!(segments, _SIRSegment(piece.left, piece.right, slope, mass))
    end
    prefix += piece.before
    exposure = next_exposure
  end
  return segments
end

# Very large rates and windows can overflow an exposure even though the
# distribution near its mode is representable. Recenter the log masses
# in wider arithmetic before converting them back to Float64.
function _wide_time_segments(pieces, suffix)
  masses = Tuple{_TimePiece,Float64,Rational{BigInt},Float64}[]
  prefix, exposure = 0.0, zero(Rational{BigInt})
  for (k, piece) in enumerate(pieces)
    width = piece.right - piece.left
    exact_slope = Rational{BigInt}(piece.slope.main) + Rational{BigInt}(piece.slope.residual)
    slope = Float64(exact_slope)
    next_exposure = exposure + exact_slope * Rational{BigInt}(width)
    factors = prefix + suffix[k] + piece.jump
    if isfinite(factors)
      peak = max(exposure, next_exposure)
      logscale = factors + _time_logscale(slope, width)
      push!(masses, (piece, slope, peak, logscale))
    end
    prefix += piece.before
    exposure = next_exposure
  end
  isempty(masses) && return _SIRSegment[]
  best = maximum(row -> row[3], masses)
  return [_SIRSegment(p.left, p.right, slope, _RateSum(Float64(peak - best), scale))
          for (p, slope, peak, scale) in masses]
end

function _draw_conditional_time(rng, segments)
  isempty(segments) && return nothing
  best = first(segments).logmass
  for s in segments
    _log_difference(s.logmass, best) > 0 && (best = s.logmass)
  end
  probabilities = Weights([exp(_log_difference(s.logmass, best)) for s in segments])
  segment = sample(rng, segments, probabilities)
  return _truncated_exponential_time(segment.left, segment.right, segment.slope, rand(rng))
end

function _truncated_exponential_time(left, right, slope, u)
  width = right - left
  magnitude = abs(slope)
  z = magnitude * width
  distance = z <= eps(Float64) ? u * width : -log1p(u * expm1(-z)) / magnitude
  time = slope > 0 ? right - distance : left + distance
  return left < time < right ? time : nothing
end

function _nonlinear_time_score(problem, draw)
  score = draw.score.genetic
  for (law, data) in _observations(problem.law, problem.data)
    law isa VisitSchedule && continue
    score += observation_loglikelihood(draw.history, law, data, draw.parameters)
  end
  return score
end

function apply_move(rng, ::EventTimeGibbs, problem, draw, work)
  problem.model.conditioning === :fixed ||
    throw(ArgumentError("EventTimeGibbs requires fixed follow-up"))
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
  proposed = _rescore(work, problem, draw, retime(h, e.id, time))
  proposed === nothing && return _infeasible(work, draw)
  if _move_kind(EventTimeGibbs(), problem) === :mh
    ratio = _nonlinear_time_score(problem, proposed) - _nonlinear_time_score(problem, draw)
    log(rand(rng)) < ratio || return _rejected(work, draw)
  end
  return _accepted(work, proposed)
end
