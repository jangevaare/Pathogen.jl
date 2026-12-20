# Compact histories retain -Inf for an initial condition and NaN for an
# unvisited state. Neither sentinel crosses the conversion boundary.
function state_at(events::Events{S}, i::Integer, time::Real; side::Symbol=:right) where S
  side in (:left, :right) || throw(ArgumentError("Expected :left or :right"))
  state = first(_course(S)).from
  for edge in _course(S)
    t = events[edge.to][i]
    if t == -Inf || t < time || (side === :right && t == time)
      state = edge.to
    end
  end
  return state
end

"""
    History(events::Events[, window])

With a supplied window the dates must be distinct and within the window.
Without a window, preserve the original column and roster order at ties.
The resulting interval just encloses the dates for legacy replay. It is
not observed follow-up. Entry markers must form a prefix of the course.
"""
function History(events::Events{S}, window=nothing) where S
  n = individuals(events)
  course = _course(S)
  initial = fill(first(course).from, n)
  jumps = Event[]
  for (k, edge) in enumerate(course), i in 1:n
    t = events[edge.to][i]
    if t == -Inf
      initial[i] == edge.from ||
        throw(ArgumentError("Initial event dates must form a prefix of the course for individual $i"))
      initial[i] = edge.to
    elseif !isnan(t)
      push!(jumps, Event((k - 1) * n + i, i, edge.name, t))
    end
  end
  if window === nothing
    first_time = isempty(jumps) ? 0.0 : minimum(e -> e.time, jumps)
    last_time = isempty(jumps) ? 0.0 : maximum(e -> e.time, jumps)
    return History(DiseaseGraph(S), initial, (prevfloat(first_time), last_time), jumps;
                   ties=:course, inferred_window=true)
  end
  return History(DiseaseGraph(S), initial, window, jumps)
end

function Events{S}(h::History) where S <: DiseaseStateSequence
  course = _course(S)
  events = Events{S}(h.initial)
  for e in h
    edge = transition(h.graph, e.transition)
    edge in course && isnan(events[edge.to][e.individual]) ||
      throw(ArgumentError("The history cannot be represented by Events{$S}"))
    events[edge.to][e.individual] = e.time
  end
  return events
end
