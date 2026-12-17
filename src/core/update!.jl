function update!(events::Events{T}, event::Event) where T
  events[_course_edge(T, event).to][event.individual] = event.time
  return events
end

function update!(states::DiseaseStates, event::Event, ::Type{T}) where T <: DiseaseStateSequence
  states[event.individual] = _course_edge(T, event).to
  return states
end

function update!(net::TransmissionNetwork, link::Transmission)
  i = link.child.individual
  if link.source === nothing
    net.external[i] = true
  else
    net.internal[link.source.individual, i] = true
  end
  return net
end

update!(net::TransmissionNetwork, ::Nothing) = net

function update!(tr::Union{Nothing,TransmissionRates}, rates::EventRates{T},
                 event::Event, states::DiseaseStates, pop::Population,
                 rf::RiskFunctions{T}, rp::RiskParameters{T};
                 transmission_rate_cache=nothing, rate_total=nothing) where T<:DiseaseStateSequence
  length(states) == individuals(rates) == individuals(pop) ||
    throw(DimensionMismatch("States, rates and population must have equal lengths"))
  m = _course_process(rates, rf, pop, states, tr, transmission_rate_cache)
  edge = transition(m.graph, event.transition)
  _table_jump!(rates.table, m, (risk=rp,), states, 1, event.individual, edge)
  rate_total === nothing || (rate_total[] = _table_total(rates.table))
  return tr, rates
end
