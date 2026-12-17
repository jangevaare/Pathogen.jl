# Keep the mark, waiting time and source draws in the same order as
# the original notebook simulations, even when the next jump lies
# beyond the requested horizon.
function _arrival(rng, sim::Simulation, work, table, m, p, time, boundary, period, person, id)
  event = generate(rng, Event, sim.event_rates, time)
  event === nothing && return nothing
  link = _simulated_source(rng, sim, event)
  return event.time <= boundary ? (event, link) : nothing
end

function _simulated_source(rng, sim::Simulation{S}, event) where S
  rates = sim.transmission_rates
  return rates === nothing ? nothing : generate(rng, Transmission, rates, event, S)
end

function _record_jump!(sim::Simulation{S,M}, event, transmission) where {S,M}
  update!(sim.events, event)
  M === ILM || update!(sim.transmission_network, transmission)
  sim.course.iterations += 1
  sim.course.time = event.time
  return sim
end
