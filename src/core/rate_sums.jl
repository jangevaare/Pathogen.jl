# Carry small rates through large changes of slope. A near neighbour can
# contribute many orders of magnitude more than the other hazards combined.
struct _RateSum
  main::Float64
  residual::Float64
end
_RateSum() = _RateSum(0.0, 0.0)
function _add_rate(a::_RateSum, b)
  s = a.main + b
  error = abs(a.main) >= abs(b) ? (a.main - s) + b : (b - s) + a.main
  return _RateSum(s, a.residual + error)
end
_value(x::_RateSum) = x.main + x.residual
_log_difference(a::_RateSum, b::_RateSum) = (a.main - b.main) + (a.residual - b.residual)

# Subtracting the rates first can discard a small hazard that matters
# after cancellation. Accumulate the signed exposure integrals separately.
function _exposure_difference(delta, old, new, duration)
  for rate in (old, -new)
    area = rate * duration
    delta = _add_rate(_add_rate(delta, area), fma(rate, duration, -area))
  end
  return delta
end

struct _TimeSegment
  left::Float64
  right::Float64
  slope::Float64
  logmass::_RateSum
end

function _draw_conditional_time(rng, segments, limits=nothing)
  isempty(segments) && return nothing
  if length(segments) == 1 && limits !== nothing
    segment = first(segments)
  else
    segment = _sample_segment(rng, segments)
  end
  return _truncated_exponential_time(segment.left, segment.right, segment.slope, rand(rng), limits)
end

function _sample_segment(rng, segments)
  best = first(segments).logmass
  for s in segments
    _log_difference(s.logmass, best) > 0 && (best = s.logmass)
  end
  probabilities = Weights([exp(_log_difference(s.logmass, best)) for s in segments])
  return sample(rng, segments, probabilities)
end

# Draw the distance from the higher-density endpoint so the exponential
# argument stays nonpositive even on very steep segments.
function _truncated_exponential_time(left, right, slope, u, limits=nothing)
  width = right - left
  magnitude = abs(slope)
  z = magnitude * width
  distance = z <= eps(Float64) ? u * width : -log1p(u * expm1(-z)) / magnitude
  time = slope > 0 ? right - distance : left + distance
  lo, hi = limits === nothing ? (left, right) : limits
  return lo < time < hi ? time : nothing
end
