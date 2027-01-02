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

# Direct, positive rates need only one pass to find the total in
# ordinary units. Rescale to sample a subnormal total or an overflow.
function _rate_scale(rates)
  total = sum(last,rates)
  floatmin(Float64) <= total < Inf && return 1.0,total
  peak = maximum(last,rates)
  return peak,sum(value/peak for (_,value) in rates)
end

# An origin with positive support can have a probability too small
# to represent outside log space.
function _rate_logprob(value,scale,total)
  mass = (value/scale)/total
  return mass >= floatmin(Float64) ? log(mass) : (log(value)-log(scale))-log(total)
end

# Resolving a rounded threshold must use the original variate. Converting
# the already summed rates would lose the small alternatives a second time.
@noinline function _exact_rate_origin(rates,u)
  target = _ExactRate(u) * sum(row -> _ExactRate(last(row)),rates)
  for option in rates
    target -= _ExactRate(last(option))
    target < 0 && return option
  end
  throw(ArgumentError("Expected positive rates and a uniform draw in [0, 1)"))
end

function _rate_origin(rates,u,scale,total)
  target = u * total
  for option in rates
    mass = scale == 1.0 ? last(option) : last(option)/scale
    remaining = target - mass
    if remaining < 0
      # Allow for rounding the sum, scaling, multiplying by u and
      # subtracting up to one term per source. Check both endpoints.
      min(target,-remaining) > 8length(rates)*eps(total) && return option
      break
    end
    target = remaining
  end
  return _exact_rate_origin(rates,u)
end

function _draw_rate_origin(rng, rates)
  scale,total = _rate_scale(rates)
  selected = _rate_origin(rates,rand(rng),scale,total)
  return first(selected) => _rate_logprob(last(selected),scale,total)
end
