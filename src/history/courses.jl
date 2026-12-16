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
    History(events::Events, window)

Convert a one-pass history to explicit occurrences. Simultaneous finite
jumps and jumps outside the process window cannot be converted. Entries
at -Inf must form a prefix of each person's course.
"""
function History(events::Events{S}, window) where S
  n = individuals(events)
  course = _course(S)
  initial = fill(first(course).from, n)
  jumps = Occurrence[]
  for (k, edge) in enumerate(course), i in 1:n
    t = events[edge.to][i]
    if t == -Inf
      initial[i] == edge.from ||
        throw(ArgumentError("Initial event dates must form a prefix of the course for individual $i"))
      initial[i] = edge.to
    elseif !isnan(t)
      push!(jumps, Occurrence((k - 1) * n + i, i, edge.name, t))
    end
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
