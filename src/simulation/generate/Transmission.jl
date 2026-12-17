function generate(rng::AbstractRNG,
                  ::Type{Transmission},
                  tr::TransmissionRates,
                  event::Event, ::Type{T}) where T <: DiseaseStateSequence
  _course_edge(T, event).acquisition || return nothing
  return generate(rng, Transmission, tr, nothing, event.individual)
end
