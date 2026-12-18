# Centered dates can include both spellings of zero. They denote the
# same instant for ordering, period changes and observation lookups.
_time_key(t) = iszero(t) ? 0.0 : t

"""
    Event(id, individual, transition, time)

One jump. The positive `id` is unique within a history and does not encode
the position of the jump in time order.
"""
struct Event
  id::Int
  individual::Int
  transition::Symbol
  time::Float64

  function Event(id::Integer, individual::Integer, transition::Symbol, time::Real)
    id > 0 && individual > 0 || throw(ArgumentError("IDs must be positive"))
    isfinite(Float64(time)) || throw(ArgumentError("Event times must be finite"))
    return new(id, individual, transition, _time_key(Float64(time)))
  end
end

Event(time::Real, event::Event) = Event(event.id, event.individual, event.transition, time)

# In the one-pass date view a column and person give a stable event ID.
function _course_event(::Type{S}, time, i, state, n) where S <: DiseaseStateSequence
  k = findfirst(t -> t.to === state, _course(S))
  k === nothing && throw(ArgumentError("Invalid destination for $S"))
  return Event((k-1)*n+i, i, _course(S)[k].name, time)
end

function _course_edge(::Type{S}, e::Event) where S <: DiseaseStateSequence
  for edge in _course(S)
    edge.name === e.transition && return edge
  end
  throw(ArgumentError("Unknown transition $(e.transition) in $S"))
end
