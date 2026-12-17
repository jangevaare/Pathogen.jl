function generate(rng::AbstractRNG,
                  ::Type{Transmission},
                  tr::TransmissionRates,
                  event::Event, ::Type{T}) where T <: DiseaseStateSequence
  id = event.individual
  if _course_edge(T, event).acquisition
    external_or_internal = Weights([tr.external[id]; sum(tr.internal[:,id])])
    if sum(external_or_internal) == 0.0
      @error "All transmission rates = 0.0, No transmission can be generated"
      return nothing
    elseif sample(rng, [true; false], external_or_internal)
      @debug "Exogenous transmission generated"
      return ExogenousTransmission(id)
    else
      source = sample(rng, 1:individuals(tr), Weights(tr.internal[:, id]))
      @debug "Endogenous transmission generated (source id = $source)"
      return EndogenousTransmission(id, source)
    end
  else
    @debug "No transmission generated"
    return nothing
  end
end
