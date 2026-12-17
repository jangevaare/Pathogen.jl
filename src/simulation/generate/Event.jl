function generate(rng::AbstractRNG,
                  ::Type{Event},
                  rates::EventRates{T},
                  time::Float64) where T <: DiseaseStateSequence
  destinations = collect(_destinations(T))
  totals = Weights([sum(rates[state]) for state in destinations])
  if sum(totals) == Inf
    new_state = sample(rng, destinations, totals)
    id = sample(rng, 1:individuals(rates), Weights(rates[new_state]))
    return _course_event(T, time, id, new_state, individuals(rates))
  elseif sum(totals) == 0.0
    return nothing
  else
    # Generate new state
    new_state = sample(rng, destinations, totals)
    # Generate event individual
    id = sample(rng, 1:individuals(rates), Weights(rates[new_state]))
    scale = 1.0 / sum(totals)
    # A subnormal hazard can have an unrepresentable mean waiting time.
    wait = isfinite(scale) ? rand(rng, Exponential(scale)) : randexp(rng) / sum(totals)
    date = time + wait
    isfinite(date) || return nothing
    return _course_event(T, date, id, new_state, individuals(rates))
  end
end