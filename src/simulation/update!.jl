function update!(sim::Simulation{T, M},
                 event::Event,
                 transmission::Union{Nothing,Transmission}) where {T <: DiseaseStateSequence, M <: AbstractILM}
  if event.time < sim.time
    error("Time of a new event must be >= that of the previous event")
  elseif event.time < Inf
    update!(sim.events, event)
    M == ILM || update!(sim.transmission_network, transmission)
    update!(sim.disease_states, event, T)
    update!(sim.transmission_rates,
            sim.event_rates,
            event,
            sim.disease_states,
            sim.population,
            sim.risk_functions,
            sim.risk_parameters)
    # Count the iteration as having occurred
    sim.course.iterations += 1
  end
  # Update simulation time
  sim.course.time = event.time
  return sim
end