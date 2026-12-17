# The conditional probability can underflow before taking its logarithm.
function _first_jump(rate, total)
  fraction = rate / total
  return fraction < floatmin(Float64) ? log(rate) - log(total) : log(fraction)
end

function loglikelihood(rp::RiskParameters{T},
                       rf::RiskFunctions{T},
                       events::Events{T},
                       pop::Population,
                       starting_states::DiseaseStates;
                       loglikelihood_output::Bool=true,
                       transmission_rates_output::Bool=true,
                       transmissions_output::Bool=true,
                       early_decision_value::Float64=-Inf,
                       transmission_rate_cache::Union{Nothing, TransmissionRateCache}=nothing,
                       workspace::Union{Nothing, LikelihoodWorkspace{T}}=nothing) where T <: DiseaseStateSequence
  n = individuals(pop)
  length(starting_states) == individuals(events) == n || throw(DimensionMismatch("Population, states and events must have equal lengths"))
  valid_states = convert(DiseaseStates, T)
  all(state -> state in valid_states, starting_states) || throw(ArgumentError("Invalid initial disease state"))
  work = workspace === nothing ? LikelihoodWorkspace(T, n) : workspace
  length(work.states) == n || throw(DimensionMismatch("Likelihood workspace size differs from population"))
  copyto!(work.states, starting_states)
  tr, rates = work.course.transmission_rates, work.course.event_rates
  tr === nothing || _initialize!(tr, work.states, pop, rf, rp)
  _initialize!(rates, tr, work.states, pop, rf, rp)
  work.course.rate_total[] = sum(rates)
  empty!(work.course.transmissions)
  event_order = _event_order!(work, events)
  states = _destinations(T)
  ll = 0.0
  last_time = nothing
  for (i, index) in enumerate(event_order)
    id = mod1(index, n)
    new_state = states[fld(index-1, n)+1]
    time = events[new_state][id]
    time == -Inf && continue
    isnan(time) && break
    event = _course_event(T, time, id, new_state, n)
    if tr !== nothing && transmissions_output && _course_edge(T, event).acquisition
      push!(work.course.transmissions, id)
    end
    if loglikelihood_output
      # Refresh occasionally to bound drift from incremental total updates.
      if i % 256 == 0 || work.course.rate_total[] <= 0.0
        work.course.rate_total[] = sum(rates)
      end
      total = work.course.rate_total[]
      event_rate = rates[new_state][id]
      if !(total > 0.0 && event_rate > 0.0) || !isfinite(total) || !isfinite(event_rate)
        ll = -Inf
        break
      end
      if last_time === nothing
        ll += _first_jump(event_rate, total)
      else
        ll += log(event_rate) - total * (time - last_time)
      end
      # Partial continuous-time log densities are not acceptance bounds. The
      # threshold keyword remains accepted, but cannot safely prune this replay.
      if !isfinite(ll)
        ll = -Inf
        break
      end
    end
    last_time = time
    update!(work.states, event, T)
    update!(tr, rates, event, work.states, pop, rf, rp;
            transmission_rate_cache=transmission_rate_cache, rate_total=work.course.rate_total)
  end
  return loglikelihood_output ? ll : nothing,
         transmission_rates_output ? tr : nothing,
         transmissions_output && tr !== nothing ? work.course.transmissions : nothing
end
