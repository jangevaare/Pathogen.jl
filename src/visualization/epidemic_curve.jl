function _count_by_state(events::Events{T}, state::DiseaseState, time) where T
  state in T || throw(ArgumentError("Invalid state specified"))
  return count(i -> state_at(events, i, time) == state, 1:individuals(events))
end

_state_color(::Type{S}, state) where S <: DiseaseStateSequence = findfirst(==(state), convert(Tuple, S))

function _epidemic_curve(events::Events{T}, state::DiseaseState, lo, hi) where T
  lo < hi || throw(ArgumentError("Minimum time must be less than maximum time"))
  state in T || throw(ArgumentError("Invalid state specified"))
  times = Float64[lo, hi]
  for edge in _course(T)
    if state == edge.from || state == edge.to
      append!(times, (t for t in events[edge.to] if lo < t < hi))
    end
  end
  sort!(times)
  return times, _epidemic_curve(events, state, times)
end

function _epidemic_curve(events::Events{T},
                         state::DiseaseState,
                         times) where T <: DiseaseStateSequence
  return [_count_by_state(events, state, time) for time in times]
end

@recipe function f(events::Events{T},
                   state::DiseaseState,
                   min, max) where {
                   T <: DiseaseStateSequence}
  xguide --> "Time"
  yguide --> "N"
  label --> string(state)
  linecolor --> _state_color(T, state)
  seriestype --> :steppost
  _epidemic_curve(events, state, min, max)
end

@recipe function f(events::Events{T},
                   state::DiseaseState) where T <: DiseaseStateSequence
  events, state, 0.0, maximum(events)
end

@recipe function f(
  events::Events{S},
  min,
  max) where {
  S <: DiseaseStateSequence}

  for s in convert(Tuple, S)
    @series begin
      events, s, min, max
    end
  end
end

@recipe function f(events::Events{T}) where T <: DiseaseStateSequence
  events, 0.0, maximum(events)
end


@recipe function f(events::Events{T},
                   state::DiseaseState,
                   times) where {
                   T <: DiseaseStateSequence}
  xguide --> "Time"
  yguide --> "N"
  label --> string(state)
  linecolor --> _state_color(T, state)
  seriestype --> :steppost
  times, _epidemic_curve(events, state, times)
end


@recipe function f(
  events::Events{S},
  times) where {
  S <: DiseaseStateSequence}
  for s in convert(Tuple, S)
    @series begin
      events, s, times
    end
  end
end
