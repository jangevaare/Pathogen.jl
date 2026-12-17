# Swap infection dates a < b. The child inherits the parent's source and
# any transmissions between a and b. Later children keep their parents.
function _reverse_transmission!(e, parents, c)
  p = parents[c]
  a, b = e.infection[p], e.infection[c]
  for k in eachindex(parents)
    if parents[k] == p && a < e.infection[k] < b
      parents[k] = c
    end
  end
  parents[c], parents[p] = parents[p], c
  e.infection[c], e.infection[p] = a, b
  return nothing
end

# For a fixed risk vector the parent-conditioned epidemic density has
# one selected rate per jump. The only survival integral that changes
# is over (a,b), where one infectious and one susceptible person trade
# places. The first and last event times and initial total stay fixed.
function _sir_reversal_logratio(e, parents, obs, extents, rates, c)
  p = parents[c]
  p > 0 || return -Inf
  a, b = e.infection[p], e.infection[c]
  isfinite(a) && isfinite(b) && a < b || return -Inf
  lo, hi = extents.infection
  for k in (p, c)
    t = obs.infection[k]
    t - hi <= a && b <= t - lo && b < _until_time(e.removal[k]) || return -Inf
  end
  h = parents[p]
  w = rates.pair
  ep, ec = rates.sparks[p], rates.sparks[c]
  old = h == 0 ? ep : w[h, p]
  new = h == 0 ? ec : w[h, c]
  new > 0 && w[c, p] > 0 || return -Inf
  logratio = log(new) - log(old) + log(w[c, p]) - log(w[p, c])

  gap = b - a
  delta = _exposure_difference(_RateSum(), rates.removal[p], rates.removal[c], gap)
  delta = _exposure_difference(delta, ec, ep, gap)
  delta = _exposure_difference(delta, w[p, c], w[c, p], gap)
  for k in eachindex(parents)
    (k == p || k == c) && continue
    t = _until_time(e.infection[k])
    # With another infection at an endpoint, handing over only the
    # children strictly between a and b could break the inverse.
    (t == a || t == b) && return -Inf
    if parents[k] == p && a < t < b
      w[c, k] > 0 || return -Inf
      logratio += log(w[c, k]) - log(w[p, k])
    end
    susceptible = max(0.0, min(t, b) - a)
    infectious = max(0.0, min(_until_time(e.removal[k]), b) - max(t, a))
    delta = _exposure_difference(delta, w[p, k], w[c, k], susceptible)
    delta = _exposure_difference(delta, w[k, c], w[k, p], infectious)
  end
  delta = _add_rate(delta, logratio)
  result = delta.main + delta.residual
  # The current history has finite score. A newly active pair can have
  # an overflowing exposure even when its rate and the gap are finite.
  return isfinite(result) ? result : -Inf
end

# Subtracting the rates first can discard a small hazard that matters
# after cancellation. Accumulate the signed exposure integrals separately.
function _exposure_difference(delta, old, new, duration)
  for rate in (old, -new)
    area = rate * duration
    delta = _add_rate(_add_rate(delta, area), fma(rate, duration, -area))
  end
  return delta
end

function _sir_reversals!(rng, m, e, network, rates, infections, steps, mc)
  # Parents only need to persist until the full conditional network redraw.
  parents = [something(_source(i, network), 0) for i in eachindex(e.infection)]
  for _ in 1:steps
    # Sample all finite recipients with replacement, including ineligible
    # ones. The inverse chooses the old parent with the same probability.
    started = time_ns()
    c = rand(rng, infections)
    ratio = _sir_reversal_logratio(e, parents, m.event_observations, m.event_extents, rates, c)
    accepted = isfinite(ratio) && log(rand(rng)) <= ratio
    accepted && _reverse_transmission!(e, parents, c)
    _tally!(mc, "Reversal", :mh, accepted, accepted, started; feasible=isfinite(ratio))
  end
end
