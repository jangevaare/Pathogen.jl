"""
    ResamplePath()

Uniformly select one of the fixed `hidden` roster indices. Simulate its
entire path with all other paths held fixed. Metropolis correction uses
both proposal densities and the change in every person's risk. This can
change the number of events, including to or from zero.
"""
struct ResamplePath end

"""
    UpdateParameters([update])

A complete transition on the scalar parameters that have priors. By
default propose independently from all their priors. A callback accepts
`(rng, logdensity, current)` and must leave that conditional invariant.
"""
struct UpdateParameters{F}
  update::F
end
UpdateParameters() = UpdateParameters(nothing)

"""
    ShiftEventTime(width)

Move one uniformly selected event of a hidden person by a centered
Gaussian increment of standard deviation `width`. Keep the same event
identities, within-person order and, in a joint chain, source assignments.
This move alone cannot change infection status or event count.
"""
struct ShiftEventTime
  width::Float64
  function ShiftEventTime(width::Real)
    isfinite(width) && width > 0 || throw(ArgumentError("Use a positive finite width"))
    return new(width)
  end
end

"""Resample every source from its conditional distribution in a TN-ILM."""
struct ResampleSources end

"""
    WithSources(move)

Temporarily draw sources for a decomposable conventional ILM, apply a
joint invariant transition and discard the sources before returning.
"""
struct WithSources{T}
  move::T
end

"""
    apply_move(rng, move, problem, draw, workspace) -> HistoryDraw

Extend this function to compose a complete invariant transition with the
built-in moves. Treat problem and draw as read-only. Workspace contents
may be overwritten and are never part of the accepted state. Return a
supported state with a fresh score and, in a TN-ILM, all source links.
Preserve fixed paths and any explicit jump bound on hidden paths.
"""
function apply_move(rng, ::ResamplePath, problem, draw, work)
  m, h, p = problem.model, draw.history, draw.parameters
  if isempty(problem.hidden)
    return _complete(rng, m, h, p, draw.score)
  end
  i = rand(rng, problem.hidden)
  proposed = _propagate(rng, work, m, p, problem.nmax, i, h; fitting=true)
  score = _candidate(work, problem, proposed, p)
  if score !== nothing
    # q is a density on ordered jump times with discrete transition marks.
    # The fixed 1/length(hidden) selection probability cancels. No change
    # of coordinates is made. Only this person's jump and survival terms
    # cancel, leaving the effect on the rest of the roster and the data.
    forward = _path_logdensity!(work, m, proposed, p, i)
    reverse = _path_logdensity!(work, m, h, p, i)
    ratio = ((score.epidemic - forward) - (draw.score.epidemic - reverse)) +
            (score.observation - draw.score.observation)
    if isfinite(forward) && isfinite(reverse) && log(rand(rng)) < ratio
      return _complete(rng, m, proposed, p, score)
    end
  end
  return _complete(rng, m, h, p, draw.score)
end

function apply_move(rng, move::UpdateParameters, problem, draw, work)
  priors = problem.priors
  isempty(priors) && return draw
  m, h, p = problem.model, draw.history, draw.parameters
  function evaluate(x)
    x isa AbstractVector{<:Real} || throw(ArgumentError("Expected a numeric parameter vector"))
    q = _parameters_from_vector(p, priors, x)
    return q, _candidate(work, problem, h, q)
  end
  if move.update === nothing
    q, score = evaluate([rand(rng, prior) for prior in values(priors)])
    if score !== nothing
      # The prior is also the independence proposal. Its two log densities
      # cancel in the acceptance ratio but remain in the stored target.
      ratio = (score.epidemic - draw.score.epidemic) + (score.observation - draw.score.observation)
      log(rand(rng)) < ratio && return _complete(rng, m, h, q, score)
    end
    return _complete(rng, m, h, p, draw.score)
  end
  function target(x)
    _, score = evaluate(x)
    return score === nothing ? -Inf : _marginal(score)
  end
  x = move.update(rng, target, _parameter_vector(p, priors))
  # A callback can probe many states and return a different one.
  q, score = evaluate(x)
  score === nothing && throw(ArgumentError("risk_update returned unsupported parameters"))
  return _complete(rng, m, h, q, score)
end

function _time_edit(h, e, time)
  h.window[1] < time <= h.window[2] || return nothing
  for other in h
    other.id == e.id && continue
    time == other.time && return nothing
    if other.individual == e.individual && (other.time < time) != (other.time < e.time)
      return nothing
    end
  end
  return retime(h, e.id, time)
end

function apply_move(rng, move::ShiftEventTime, problem, draw, work)
  h = draw.history
  options = [e for e in h if e.individual in problem.hidden]
  isempty(options) && return draw
  e = rand(rng, options)
  proposed = _time_edit(h, e, e.time + move.width * randn(rng))
  proposed === nothing && return draw
  score = replay(problem.model, proposed, draw.parameters; workspace=work, sources=draw.sources,
                 law=problem.law, data=problem.data, priors=problem.priors)
  if isfinite(sum(score)) && log(rand(rng)) < sum(score) - sum(draw.score)
    return HistoryDraw(proposed, draw.parameters, draw.sources, score)
  end
  return draw
end

function apply_move(rng, ::ResampleSources, problem, draw, work)
  draw.sources === nothing && throw(ArgumentError("ResampleSources needs a TNILM"))
  return _complete(rng, problem.model, draw.history, draw.parameters, draw.score)
end

function apply_move(rng, step::WithSources, problem, draw, work)
  draw.sources === nothing || throw(ArgumentError("WithSources needs a conventional ILM"))
  m = problem.model
  joint = EpidemicModel(TNILM, m.graph, m.population, m.initial, m.window, m.rates; changes=m.changes)
  spec = HistoryProblem(joint, problem.law, problem.data, problem.parameters, problem.priors,
                        problem.hidden, problem.nmax)
  state = _complete(rng, joint, draw.history, draw.parameters, draw.score)
  result = apply_move(rng, step.move, spec, state, work)
  return _complete(rng, m, result.history, result.parameters, result.score)
end

"""
    SwapPaths()

Choose two hidden roster indices independently and uniformly. For two
distinct people with the same initial state, exchange their entire paths,
including their event times. Recompute the marginal target and restore
sources if needed. This symmetric move can change case order while
preserving the population's unordered event times.
"""
struct SwapPaths end

function _exchange(h, i, j)
  (i == j || h.initial[i] != h.initial[j]) && return nothing
  events = copy(h.events)
  for k in eachindex(events)
    e = events[k]
    who = e.individual
    if who == i || who == j
      events[k] = Event(e.id, who == i ? j : i, e.transition, e.time)
    end
  end
  return History(h.graph, h.initial, h.window, events)
end

function apply_move(rng, ::SwapPaths, problem, draw, work)
  m, h, p = problem.model, draw.history, draw.parameters
  isempty(problem.hidden) && return _complete(rng, m, h, p, draw.score)
  i, j = rand(rng, problem.hidden), rand(rng, problem.hidden)
  proposed = _exchange(h, i, j)
  if proposed !== nothing
    score = _candidate(work, problem, proposed, p)
    if score !== nothing && log(rand(rng)) < _marginal(score) - _marginal(draw.score)
      return _complete(rng, m, proposed, p, score)
    end
  end
  return _complete(rng, m, h, p, draw.score)
end
