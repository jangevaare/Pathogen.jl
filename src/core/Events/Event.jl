# Centered dates can include both spellings of zero. They denote the
# same instant for ordering, period changes and observation lookups.
_time_key(t) = iszero(t) ? 0.0 : t

"""
    Event(individual, transition, time)
    Event(id, individual, transition, time)

One change of state, for example `Event(2, :S => :I, 3.5)`. For parallel
causes use a triple such as `(:S, :I, :household)`. When omitted, `History`
assigns an ID. The positive `id` is unique within a history and does not encode
the position of the jump in time order.
"""
struct Event
  id::Int
  individual::Int
  transition::_EdgeReference
  time::Float64

  function Event(id::Integer, individual::Integer, transition::_EdgeReference, time::Real)
    id > 0 && individual > 0 || throw(ArgumentError("IDs must be positive"))
    isfinite(Float64(time)) || throw(ArgumentError("Event times must be finite"))
    return new(id, individual, transition, _time_key(Float64(time)))
  end
  function Event(individual::Integer, transition::_EdgeReference, time::Real)
    individual > 0 || throw(ArgumentError("The person index must be positive"))
    isfinite(Float64(time)) || throw(ArgumentError("Event times must be finite"))
    return new(0, individual, transition, _time_key(Float64(time)))
  end
end

Event(time::Real, event::Event) = Event(event.id, event.individual, event.transition, time)
