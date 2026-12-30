function _check_network_prior(prior, n)
  prior === nothing && return
  individuals(prior) == n || throw(DimensionMismatch("Network prior size differs from roster"))
  for a in (prior.external, prior.internal)
    all(x -> isfinite(x) && x >= 0, a) || throw(ArgumentError("Invalid source weights"))
  end
end

# Add the logarithms before normalizing. A positive rate and prior can
# each be representable even when their product underflows or overflows.
function _origin_log!(logs, origin, rate, weight)
  if rate > 0 && weight > 0
    push!(logs, origin => log(rate) + log(weight))
  end
  return logs
end

function _normalize_origins!(logs)
  isempty(logs) && return logs
  peak = maximum(last, logs)
  normalizer = log(sum(exp(x - peak) for (_, x) in logs))
  for k in eachindex(logs)
    source, value = logs[k]
    logs[k] = source => (value - peak) - normalizer
  end
  return logs
end

function _draw_origin(rng, logs)
  u = rand(rng)
  fallback = first(logs)
  for option in logs
    mass = exp(last(option))
    iszero(mass) && continue
    fallback = option
    u -= mass
    u < 0 && return option
  end
  # Rounding can put u just above the cumulative sum. Trailing
  # assignments may have zero probability under the sequences.
  return fallback
end

# Scale positive rates by their largest entry before summing. This keeps
# the threshold finite even when the original rates would overflow.
function _rate_scale(rates)
  peak = maximum(last,rates)
  return peak,sum(value/peak for (_,value) in rates)
end
_rate_logprob(value,peak,total) = (log(value) - log(peak)) - log(total)

function _draw_rate_origin(rng, rates)
  peak,total = _rate_scale(rates)
  u = rand(rng)*total
  selected = first(rates)
  for option in rates
    mass = last(option)/peak
    iszero(mass) && continue
    selected = option
    u -= mass
    u < 0 && break
  end
  return first(selected) => _rate_logprob(last(selected),peak,total)
end
