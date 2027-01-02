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

struct _TimePiece
  left::Float64
  right::Float64
  slope::_RateSum
  jump::Float64
  before::Float64
  after::Float64
end

function _time_logscale(slope, width)
  z = abs(slope) * width
  return z <= eps(Float64) ? log(width) : log(-expm1(-z)) - log(abs(slope))
end

# Integrate each exponential relative to the higher endpoint. Keep
# small differences between large masses until normalization. Both
# the general and optimized conditionals use the same overflow path.
function _add_segment!(segments, left, right, slope, exposure, factors=0.0)
  width = right - left
  width > 0 || return exposure
  rise = slope.main * width
  error = fma(slope.main, width, -rise) + slope.residual * width
  after = _add_rate(_add_rate(exposure, rise), error)
  isfinite(after.main) && isfinite(after.residual) || return nothing
  if isfinite(factors)
    s = _value(slope)
    peak = s > 0 ? after : exposure
    mass = _add_rate(_add_rate(peak, factors), _time_logscale(s, width))
    push!(segments, _TimeSegment(left, right, s, mass))
  end
  return after
end

# Very large rates and windows can overflow an exposure even though the
# distribution near its mode is representable. Recenter the log masses
# in wider arithmetic before converting them back to Float64.
function _wide_time_segments(pieces, suffix)
  masses = Tuple{_TimePiece,Float64,Rational{BigInt},Float64}[]
  prefix, exposure = 0.0, zero(Rational{BigInt})
  for (k, piece) in enumerate(pieces)
    width = piece.right - piece.left
    exact_slope = Rational{BigInt}(piece.slope.main) + Rational{BigInt}(piece.slope.residual)
    slope = Float64(exact_slope)
    next_exposure = exposure + exact_slope * Rational{BigInt}(width)
    factors = prefix + suffix[k] + piece.jump
    if isfinite(factors)
      peak = max(exposure, next_exposure)
      logscale = factors + _time_logscale(slope, width)
      push!(masses, (piece, slope, peak, logscale))
    end
    prefix += piece.before
    exposure = next_exposure
  end
  isempty(masses) && return _TimeSegment[]
  best = maximum(row -> row[3], masses)
  return [_TimeSegment(p.left, p.right, slope, _RateSum(Float64(peak - best), scale))
          for (p, slope, peak, scale) in masses]
end

function _draw_conditional_time(rng, segments, limits=nothing, weights=nothing)
  isempty(segments) && return nothing
  if length(segments) == 1 && limits !== nothing
    segment = first(segments)
  else
    segment = _sample_segment(rng, segments, weights)
  end
  return _truncated_exponential_time(segment.left, segment.right, segment.slope, rand(rng), limits)
end

function _sample_segment(rng, segments, weights)
  best = first(segments).logmass
  for s in segments
    _log_difference(s.logmass, best) > 0 && (best = s.logmass)
  end
  weights = weights === nothing ? Vector{Float64}(undef,length(segments)) :
            resize!(weights,length(segments))
  for i in eachindex(segments)
    weights[i] = exp(_log_difference(segments[i].logmass,best))
  end
  return sample(rng, segments, Weights(weights))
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
