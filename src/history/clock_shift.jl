"""
    ClockShift(clock::Symbol=:clock; slope, width=Inf, people=nothing)

Jointly move hidden acquisition dates and a positive clock parameter in a
PhyloILM. Each acquisition moves with the subsequent jumps through first
infectious onset, if reached within that episode. A prefix containing an
exact event date stays fixed. Set `people` to distinct hidden roster indices
or use the default to consider all hidden people.

The common displacement `d` is uniform within `±width`, event windows and
within-person order. Multiply the clock by `exp(slope*d)`, where `slope` is
the fixed nonzero change in log clock rate per unit of time. A nonpositive
rate encountered after another update skips this step. Keep transmission
links and sequence collection dates fixed. The acceptance ratio includes
the forward and reverse displacement densities, clock Jacobian and the
complete joint score. A proposal needs a reversible date shift and a
supported joint state.

In a graph fit the clock is a named parameter with a prior, used by a
substitution callback such as `p -> JC69(p.clock)`. In a one-pass fit with
finite report windows and distinct dates, use `:clock` with an absolute
JC69 model in `extra_moves`.
"""
struct ClockShift
  clock::Symbol
  slope::Float64
  width::Float64
  people::Union{Nothing,Tuple{Vararg{Int}}}

  function ClockShift(clock::Symbol=:clock; slope::Real, width::Real=Inf, people=nothing)
    s, w = Float64(slope), Float64(width)
    isfinite(s) && !iszero(s) || throw(ArgumentError("Use a finite nonzero clock slope"))
    w > 0 || throw(ArgumentError("Use a positive clock shift width"))
    if people !== nothing
      people isa Union{Tuple,AbstractVector,AbstractSet} && !isempty(people) &&
        all(i -> i isa Integer && !(i isa Bool) && 1 <= i <= typemax(Int), people) &&
        allunique(people) || throw(ArgumentError("Supply distinct positive roster indices in people"))
      people = Tuple(Int(i) for i in people)
    end
    return new(clock, s, w, people)
  end
end

function _move_name(move::ClockShift)
  group = move.people === nothing ? "" : ", people=$(move.people)"
  return "ClockShift(:$(move.clock), slope=$(move.slope), width=$(move.width)$group)"
end

function _clock_people(move, problem)
  move.people === nothing && return problem.hidden
  all(i -> i in problem.hidden, move.people) ||
    throw(ArgumentError("ClockShift people must be hidden roster indices"))
  return move.people
end

function _clock_value(move, problem, p, priors::NamedTuple)
  problem.model.genetics.substitution isa NASM &&
    throw(ArgumentError("ClockShift requires a substitution callback in a graph fit"))
  name = move.clock
  haskey(priors, name) || throw(ArgumentError("ClockShift requires a prior for $name"))
  return getproperty(p, name)
end

function _absolute_clock(model, priors)
  return model isa JC69 && _builtin_substitution(model) &&
         fieldnames(typeof(model)) == (:λ,) && length(priors.substitution_model_prior) == 1 &&
         first(priors.substitution_model_prior) isa ContinuousUnivariateDistribution
end

function _clock_value(move, problem, p, priors::_CourseProblem)
  model = p.substitution
  move.clock === :clock && _absolute_clock(model, priors) ||
    throw(ArgumentError("One-pass ClockShift requires :clock and an absolute JC69 rate with a continuous prior"))
  return model.λ
end

function _clock_value(move, problem, p)
  problem.model isa EpidemicModel{PhyloILM} ||
    throw(ArgumentError("ClockShift requires a PhyloILM"))
  clock = Float64(_clock_value(move, problem, p, problem.priors))
  return isfinite(clock) ? clock : NaN
end

_clock_parameters(move, p, clock, ::NamedTuple) =
  merge(p, NamedTuple{(move.clock,)}((clock,)))
_clock_parameters(move, p, clock, ::_CourseProblem) = merge(p, (substitution=JC69(clock),))

function _move_kind(move::ClockShift, problem)
  _clock_value(move, problem, problem.parameters) > 0 ||
    throw(ArgumentError("ClockShift requires a finite positive starting clock rate"))
  _clock_people(move, problem)
  return :mh
end

function _select_clock_prefix!(selected, problem, h, prefix)
  unpinned = all(prefix) do event
    lo, hi = _event_time_bounds(problem, h, event)
    lo < hi
  end
  if unpinned
    for e in prefix
      selected[e.id] = nothing
    end
  end
  empty!(prefix)
  return nothing
end

# The same episode IDs are selected after the shift because the transition
# marks, within-person order and exact dates are unchanged.
function _clock_events(problem, h, people)
  selected, prefix = Dict{Int,Nothing}(), Event[]
  for i in people
    for e in events_for(h, i)
      edge = transition(h.graph, e.transition)
      if edge.acquisition || !(edge.to in h.graph.episode_states)
        _select_clock_prefix!(selected, problem, h, prefix)
      end
      if edge.acquisition || !isempty(prefix)
        push!(prefix, e)
        edge.to in h.graph.infectious && _select_clock_prefix!(selected, problem, h, prefix)
      end
    end
    _select_clock_prefix!(selected, problem, h, prefix)
  end
  return selected
end

# Retain the residual of the rounded product or quotient, as for dates.
# Use multiplication and division by the same factor in opposite directions.
function _move_clock(x, u, factor, increase)
  if increase
    midpoint = x * factor
    offset = fma(x, factor, -midpoint) + u * factor
  else
    midpoint = x / factor
    offset = (fma(-midpoint, factor, x) + u) / factor
  end
  y = midpoint + offset
  return y, (midpoint - y) + offset
end

function _shift_clock(rng, x, factor, increase)
  1 < factor < Inf || return nothing
  lo, hi = _time_offsets(x)
  u = lo + rand(rng) * (hi - lo)
  lo < u < hi || return nothing
  y, v = _move_clock(x, u, factor, increase)
  0 < y < Inf && y != x || return nothing
  left, right = _time_offsets(y)
  left < v < right || return nothing
  back, w = _move_clock(y, v, factor, !increase)
  back == x && lo < w < hi || return nothing
  return y
end

function _draw_clock_shift(rng, move, problem, h, selected, clock)
  bounds = state -> _translation_bounds(problem, first(state), selected, move.width)
  function shift(d)
    path = _translated_history(h, selected, d, rng)
    path === nothing && return nothing
    logscale = move.slope * d
    factor = exp(abs(logscale))
    rate = _shift_clock(rng, clock, factor, logscale > 0)
    rate === nothing && return nothing
    # The lifted clock offset has inverse cell-width density, cancelling
    # the cell-width mass. Scaling retains its ordinary positive-real Jacobian.
    return path, rate, copysign(log(factor), logscale)
  end
  proposal, density = _draw_shift(rng, (h, clock, 0.0), bounds, shift)
  proposal === nothing && return nothing, 0.0
  path, rate, jacobian = proposal
  return (path, rate), density + jacobian
end

function apply_move(rng, move::ClockShift, problem, draw, work)
  clock = _clock_value(move, problem, draw.parameters)
  clock > 0 || return _infeasible(work, draw)
  h, links = draw.history, _joint_links(draw)
  selected = _clock_events(problem, h, _clock_people(move, problem))
  isempty(selected) && return _infeasible(work, draw)
  proposal, correction = _draw_clock_shift(rng, move, problem, h, selected, clock)
  proposal === nothing && return _infeasible(work, draw)
  path, rate = proposal
  p = _clock_parameters(move, draw.parameters, rate, problem.priors)
  score = _candidate(work, problem, path, p)
  score === nothing && return _infeasible(work, draw)
  m = problem.model
  score = _joint_score(m, path, p, links, score, _genetic_cache(work, m, draw))
  isfinite(sum(score)) || return _infeasible(work, draw)
  epidemic = _epidemic_difference(work, m, h, draw.parameters, draw.score.epidemic,
                                 path, p, score.epidemic)
  observation = _observation_change(problem, draw, path, p, score.observation)
  ratio = _target_difference(problem, score, draw.score;
                             epidemic=epidemic, observation=observation) + correction
  log(rand(rng)) < ratio || return _rejected(work, draw)
  return _accepted(work, HistoryDraw(path, p, links, score))
end
