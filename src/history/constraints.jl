"""
    EventWindow(individual, transition, lower, upper=lower; occurrence=1)

Require the specified occurrence of a named transition for one person
during follow-up. Equal endpoints pin the event to its exact time.
The ordinal counts matching transitions in the person's path, independent
of the arbitrary editing IDs in that history.
"""
struct EventWindow
  individual::Int
  transition::Symbol
  lower::Float64
  upper::Float64
  occurrence::Int
  function EventWindow(individual::Integer, transition::Symbol, lower::Real,
                       upper::Real=lower; occurrence::Integer=1)
    individual > 0 && occurrence > 0 ||
      throw(ArgumentError("Individual and occurrence must be positive"))
    lo, hi = Float64(lower), Float64(upper)
    isfinite(lo) && isfinite(hi) && lo <= hi ||
      throw(ArgumentError("Invalid $transition window for individual $individual"))
    return new(individual, transition, lo, hi, occurrence)
  end
end

function _constraints(model, constraints)
  result = collect(EventWindow, constraints)
  sort!(result, by=w -> (w.individual, w.transition, w.occurrence))
  pinned = Set{Float64}()
  earliest = model.window[1]
  for (k, w) in enumerate(result)
    i, name = w.individual, w.transition
    i <= length(model.initial) && haskey(model.graph.index, name) ||
      throw(ArgumentError("Unknown individual $i or transition $name"))
    model.window[1] <= w.lower <= w.upper <= model.window[2] && w.upper > model.window[1] ||
      throw(ArgumentError("Window for individual $i ($name) outside follow-up"))
    if k > 1 && result[k-1].individual == i && result[k-1].transition === name
      result[k-1].occurrence == w.occurrence &&
        throw(ArgumentError("Duplicate window for individual $i ($name, occurrence $(w.occurrence))"))
      earliest < w.upper || throw(ArgumentError("Contradictory $name windows for individual $i"))
    else
      earliest = model.window[1]
    end
    earliest = max(earliest, w.lower)
    if w.lower == w.upper
      t = iszero(w.lower) ? 0.0 : w.lower
      t in pinned && throw(ArgumentError("Tied exact events at $t including individual $i"))
      push!(pinned, t)
    end
  end
  return result
end

_hidden_pins(problem) = any(w -> w.lower == w.upper && w.individual in problem.hidden,
                            problem.constraints)

function _satisfies(h, constraints)
  for w in constraints
    count = 0
    for event in events_for(h, w.individual)
      event.transition === w.transition || continue
      count += 1
      if count == w.occurrence
        w.lower <= event.time <= w.upper || return false
        break
      end
    end
    count == w.occurrence || return false
  end
  return true
end

function _event_time_bounds(problem, h, e)
  for w in problem.constraints
    w.individual == e.individual && w.transition === e.transition || continue
    ordinal = 0
    for other in events_for(h, e.individual)
      other.transition === e.transition && (ordinal += 1)
      other.id == e.id && break
    end
    ordinal == w.occurrence && return (w.lower, w.upper)
  end
  return h.window
end
