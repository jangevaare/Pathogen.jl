"""
    initialize(::Type{TransmissionRates},
                    states::DiseaseStates,
                    pop::Population,
                    rf::RiskFunctions{T},
                    rp::RiskParameters{T}) where T <: DiseaseStateSequence

Initialize `TransmissionRates` for a `Population` with specified `DiseaseStates`.
`TransmissionRates` are an array storage of rates of disease transmission between individuals.
`TransmissionRates` are specific to the defined `RiskFunctions`, and their parametrization in `RiskParameters`.
"""
function initialize(::Type{TransmissionRates},
                    states::DiseaseStates,
                    pop::Population,
                    rf::RiskFunctions{T},
                    rp::RiskParameters{T}) where T <: DiseaseStateSequence
  n_ids = length(states)
  tr = TransmissionRates(n_ids)
  return _initialize!(tr, states, pop, rf, rp)
end

function _initialize!(tr::TransmissionRates, states::DiseaseStates,
                      pop::Population, rf::RiskFunctions{T}, rp::RiskParameters{T}) where T <: DiseaseStateSequence
  fill!(tr.external, 0.0)
  fill!(tr.internal, 0.0)
  infectious = findall(==(State_I), states)
  for i in eachindex(states)
    states[i] == State_S || continue
    tr.external[i] = rf.sparks(rp.sparks, pop, i)
    # Internal exposure
    susceptibility = rf.susceptibility(rp.susceptibility, pop, i)
    for k in infectious
      tr.internal[k, i] = susceptibility *
                          rf.infectivity(rp.infectivity, pop, i, k) *
                          rf.transmissibility(rp.transmissibility, pop, k)
    end
  end
  @debug "Initialization of $T TransmissionRates complete" ∑external = sum(tr.external) ∑internal = sum(tr.internal)
  return tr
end

"""
    function initialize(::Type{EventRates},
                        tr::Union{TransmissionRates,Nothing},
                        states::DiseaseStates,
                        pop::Population,
                        rf::RiskFunctions{T},
                        rp::RiskParameters{T}) where T <: DiseaseStateSequence

Initialize `EventRates`, which represent the rates for all competing events in an epidemic (e.g. removal of individual x; exposure of individual y)
"""
function initialize(::Type{EventRates},
                    tr::Union{TransmissionRates,Nothing},
                    states::DiseaseStates,
                    pop::Population,
                    rf::RiskFunctions{T},
                    rp::RiskParameters{T}) where T <: DiseaseStateSequence
  n_ids = length(states)
  rates = EventRates{T}(n_ids)
  return _initialize!(rates, tr, states, pop, rf, rp)
end

# When no sources are requested, evaluate contributions as needed without
# storing any pair matrix. The same callback order is used in the TN model.
function _course_pair(rf, rp, pop, i, j)
  return Float64(rf.susceptibility(rp.susceptibility, pop, i) *
                 rf.infectivity(rp.infectivity, pop, i, j) *
                 rf.transmissibility(rp.transmissibility, pop, j))
end

_pressure(tr::TransmissionRates, states, pop, rf, rp, i) = sum(tr, i)
function _pressure(::Nothing, states, pop, rf, rp, i)
  # Match the Float64 storage and separate spark in TransmissionRates,
  # even if the supplied callbacks return integers or Float32 values.
  external = Float64(rf.sparks(rp.sparks, pop, i))
  value = 0.0
  for j in eachindex(states)
    if states[j] == State_I
      value += _course_pair(rf, rp, pop, i, j)
    end
  end
  return external + value
end

function _initialize!(rates::EventRates{T}, tr::Union{TransmissionRates,Nothing},
                      states::DiseaseStates, pop::Population,
                      rf::RiskFunctions{T}, rp::RiskParameters{T}) where T <: DiseaseStateSequence
  fill!(rates.infection, 0.0)
  rates.exposure === nothing || fill!(rates.exposure, 0.0)
  rates.removal === nothing || fill!(rates.removal, 0.0)
  for i in eachindex(states)
    if states[i] == State_S
      if State_E ∈ T
        rates.exposure[i] = _pressure(tr, states, pop, rf, rp, i)
      elseif State_E ∉ T
        rates.infection[i] = _pressure(tr, states, pop, rf, rp, i)
      end
    elseif states[i] == State_E
      rates.infection[i] = rf.latency(rp.latency, pop, i)
    elseif states[i] == State_I
      if State_R ∈ T
        rates.removal[i] = rf.removal(rp.removal, pop, i)
      end
    end
  end
  @debug "Initialization of $T EventRates complete" rates = [sum(rates[k]) for k in _destinations(T)]
  return rates
end
