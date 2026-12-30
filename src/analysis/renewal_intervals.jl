# Binned incidence can give many histories exactly the same Gamma law.
# Evaluate its tails once per trial value, then sum them in saved order
# to preserve both the draw weights and the rounding in a narrow gap.
function _rt_groups(laws)
  length(laws) < 16 && return nothing
  index = Dict{Tuple{Float64,Float64},Int}()
  distinct = eltype(laws)[]
  rows = Int[]
  for d in laws
    key = Distributions.params(d)
    j = get(index,key,0)
    if j == 0
      push!(distinct,d)
      j = length(distinct)
      index[key] = j
    end
    push!(rows,j)
    # Continuous dates often give distinct pressures in every draw.
    # Stop building the index if the first 128 laws all differ.
    length(rows) == length(distinct) == 128 && return nothing
  end
  length(distinct) == length(laws) && return nothing
  return (;distinct,rows,values=Vector{Tuple{Bool,Float64}}(undef,length(distinct)))
end

function _rt_probability(d,x)
  t = _rt_tail(d,x,false)
  return t > 0.5 ? (true,-_rt_tail(d,x,true)) : (false,t)
end

# A percentile can fall in the gap between two groups of histories.
# Keep small tails separate from whole units of probability so that
# 1 - a small tail cannot round to 1 before the comparison.
function _rt_residual(laws, p, x, groups)
  units = 0
  tails = _RateSum()
  if groups !== nothing
    for (i,d) in enumerate(groups.distinct)
      groups.values[i] = _rt_probability(d,x)
    end
  end
  for i in eachindex(laws)
    upper,t = groups === nothing ? _rt_probability(laws[i],x) : groups.values[groups.rows[i]]
    units += upper
    tails = _add_rate(tails,t)
  end
  gap = fma(p, Float64(length(laws)), -Float64(units))
  if gap == 0 && abs(_value(tails)) < floatmin(Float64)
    # Even the smaller tails can underflow. Compare their sums on a
    # log scale, counting each distribution on the same side as above.
    left = right = -Inf
    for d in laws
      if _rt_tail(d,x,false) > 0.5
        right = _report_logadd(right, _rt_logtail(d,x,true))
      else
        left = _report_logadd(left, _rt_logtail(d,x,false))
      end
    end
    # Only the sign is reliable at this scale.
    return left < right ? -floatmin(Float64) : floatmin(Float64)
  end
  return _value(tails) - gap
end

function _rt_tail(d, x, upper)
  # With a small shape the lower tail may be substantial even when
  # dividing x by the scale gives zero.
  if x/last(Distributions.params(d)) < floatmin(Float64)
    logF = _rt_logtail(d,x,false)
    return upper ? -expm1(logF) : exp(logF)
  end
  return upper ? ccdf(d,x) : cdf(d,x)
end

# Some versions of logccdf for Gamma throw for an extreme upper tail
# at large shape. Ask Rmath for the log probability directly.
function _rt_logtail(d, x, upper)
  a,scale = Distributions.params(d)
  if x/scale < floatmin(Float64)
    # When even x/scale underflows, the lower tail is (x/scale)^a
    # divided by Gamma(a+1), with a relative error at most x/scale.
    logF = a*(log(x)-log(scale)) + (1 + logpdf(Gamma(a+1,1.0),1.0))
    return upper ? log(-expm1(logF)) : logF
  end
  return Rmath.pgamma(x,a,scale,!upper,true)
end

function _rt_quantile(laws,p,groups=_rt_groups(laws))
  length(laws) == 1 && return quantile(first(laws),p)
  # Invert the average CDF. Averaging the component quantiles would
  # miss uncertainty in the underlying incidence and classifications.
  components = groups === nothing ? laws : groups.distinct
  lo,hi = 0.0,maximum(d -> quantile(d,p),components)
  residual(x) = _rt_residual(laws,p,x,groups)
  # A single component can overflow before the mixture's percentile.
  if isinf(hi)
    hi = floatmax(Float64)
    residual(hi) < 0 && return Inf
  end
  # Interpolate between successive evaluations only inside the bracket.
  # Bisect after two steps that cut the width by less than half. The
  # ends can be many orders of magnitude apart, even very close to zero.
  x = lo
  fx = -p * length(laws)
  trial = hi
  slow = 0
  while true
    mid = lo + (hi-lo)/2
    (mid == lo || mid == hi) && return mid
    previous, fprev = x, fx
    x = slow >= 2 || !(lo < trial < hi) ? mid : trial
    fx = residual(x)
    width = hi-lo
    if fx < 0
      lo = x
    else
      hi = x
    end
    slow = x == mid || hi-lo <= width/2 ? 0 : slow+1
    trial = fx == fprev ? NaN : x - (x-previous)*(fx/(fx-fprev))
    # Probe an adjacent float if the interpolant rounds to this endpoint.
    trial == x && (trial = fx < 0 ? nextfloat(x) : prevfloat(x))
  end
end

function _rt_moments(laws,::Type{T}=Float64) where T
  n = length(laws)
  mu(d) = T(first(Distributions.params(d))) * last(Distributions.params(d))
  center = sum(d -> mu(d)/n,laws)
  # A component mean can overflow even with a representable SD.
  !isfinite(center) && T === Float64 && return _rt_moments(laws,BigFloat)
  sd = zero(T)
  for d in laws
    shape, scale = Distributions.params(d)
    sd = hypot(hypot(sd,sqrt(T(shape)/n)*scale),(mu(d)-center)/sqrt(T(n)))
  end
  return Float64(center),Float64(sd)
end
