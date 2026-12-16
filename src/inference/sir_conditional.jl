# Conditional on a parent for each infection, with no additional network
# prior, the total infection rate at a jump cancels its denominator in the
# parent probability. All selected jump rates are constant on legal times.
# Thus only the integrated total hazard from the first to the last finite
# event varies. See benchmark/mixing/sir_times.md for the derivation.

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

struct _SIRRates
  sparks::Vector{Float64}
  removal::Vector{Float64}
  pair::Matrix{Float64}
  initial::_RateSum
  final::_RateSum
end

function _sir_rate(x)
  isfinite(x) && x >= 0 || throw(ArgumentError("SIR time updates need finite nonnegative rates"))
  return Float64(x)
end

# The replay cache stores only some pairs. An infection can move past
# another infection, making a previously unused directed rate relevant.
function _sir_rates(rf::RiskFunctions{SIR}, rp, pop, e::Events{SIR}, cache=nothing)
  n = individuals(e)
  sparks, removal, pair = zeros(n), zeros(n), zeros(n, n)
  initial, final = _RateSum(), _RateSum()
  for j in 1:n
    if !isnan(e.infection[j]) && e.removal[j] != -Inf
      removal[j] = _sir_rate(rf.removal(rp.removal, pop, j))
      e.infection[j] == -Inf && (initial = _add_rate(initial, removal[j]))
      isnan(e.removal[j]) && (final = _add_rate(final, removal[j]))
    end
  end
  for i in 1:n
    e.infection[i] == -Inf && continue
    sparks[i] = _sir_rate(rf.sparks(rp.sparks, pop, i))
    initial = _add_rate(initial, sparks[i])
    isnan(e.infection[i]) && (final = _add_rate(final, sparks[i]))
    susceptibility = rf.susceptibility(rp.susceptibility, pop, i)
    for j in 1:n
      (j == i || isnan(e.infection[j]) || e.removal[j] == -Inf) && continue
      w = cache === nothing ? nothing : cache.internal[j, i]
      if w === nothing
        w = _sir_rate(susceptibility * rf.infectivity(rp.infectivity, pop, i, j) *
                      rf.transmissibility(rp.transmissibility, pop, j))
        cache === nothing || (cache.internal[j, i] = w)
      end
      pair[j, i] = _sir_rate(w)
      e.infection[j] == -Inf && (initial = _add_rate(initial, w))
      if isnan(e.infection[i]) && isnan(e.removal[j])
        final = _add_rate(final, w)
      end
    end
  end
  return _SIRRates(sparks, removal, pair, initial, final)
end

struct _SIRSegment
  left::Float64
  right::Float64
  slope::Float64
  logmass::_RateSum
end

# The coordinate is a displacement from the current dates. Both interval
# endpoints and all knots refer to this same displacement.
mutable struct _SIRLine
  lower::Float64
  upper::Float64
  slope::_RateSum
  knots::Vector{Tuple{Float64,Float64}}
  segments::Vector{_SIRSegment}
  moving::BitVector
  translation_rate::Float64
end
_SIRLine(n) = _SIRLine(-Inf, Inf, _RateSum(), Tuple{Float64,Float64}[], _SIRSegment[], falses(n), 0.0)

function _reset_line!(line, lo, hi)
  isfinite(lo) && isfinite(hi) && lo <= 0 <= hi ||
    throw(ArgumentError("The current event is outside a finite conditional window"))
  line.lower, line.upper = lo, hi
  line.slope = _RateSum()
  line.translation_rate = 0.0
  empty!(line.knots)
  empty!(line.segments)
  return line
end

# Values at a knot have measure zero. Initialize the slope immediately
# inside the left boundary, then apply only the interior jumps.
function _before!(l, t, rate)
  if t > l.lower && !iszero(rate)
    l.slope = _add_rate(l.slope, rate)
    t < l.upper && push!(l.knots, (t, -rate))
  end
end
function _after!(l, t, rate)
  if t < l.upper && !iszero(rate)
    if t <= l.lower
      l.slope = _add_rate(l.slope, rate)
    else
      push!(l.knots, (t, rate))
    end
  end
end

function _endpoints!(line, rates, first_fixed, last_fixed, first_moving, last_moving)
  if first_fixed == Inf
    # All finite dates translate together. With no endpoint survival
    # terms the conditional is uniform, including for a sole finite date.
    empty!(line.knots)
    line.slope = _RateSum()
  else
    _before!(line, first_fixed - first_moving, rates.initial.main)
    _before!(line, first_fixed - first_moving, rates.initial.residual)
    _after!(line, last_fixed - last_moving, -rates.final.main)
    _after!(line, last_fixed - last_moving, -rates.final.residual)
  end
  return _segments!(line)
end

_until_time(t) = isnan(t) ? Inf : t

# A single removal. The current observation model requires detection by
# the latent removal time. An initial case can have a finite removal.
function _sir_line!(l, rates, e, extents, obs, network, children, id::Int)
  date = e.removal[id]
  detected = isnan(obs.infection[id]) ? -Inf : obs.infection[id]
  lower = max(obs.removal[id] - extents.removal[2], detected, e.infection[id])
  for child in children[id]
    lower = max(lower, e.infection[child])
  end
  _reset_line!(l, lower - date, obs.removal[id] - extents.removal[1] - date)
  l.slope = _add_rate(l.slope, -rates.removal[id])
  a, b = Inf, -Inf
  for k in eachindex(e.infection)
    i, r = e.infection[k], e.removal[k]
    if isfinite(i)
      a, b = min(a, i), max(b, i)
    end
    if id != k && isfinite(r)
      a, b = min(a, r), max(b, r)
    end
    _before!(l, _until_time(i) - date, -rates.pair[id, k])
  end
  return _endpoints!(l, rates, a, b, date, date)
end

# Move one or more infection dates together, leaving all removals fixed.
function _sir_line!(l, rates, e, extents, obs, network, children, group, window=(-Inf, Inf))
  fill!(l.moving, false)
  for j in group
    l.moving[j] = true
  end
  lo, hi = window
  u, v = Inf, -Inf
  for j in group
    ij = e.infection[j]
    u, v = min(u, ij), max(v, ij)
    lo = max(lo, obs.infection[j] - extents.infection[2] - ij)
    hi = min(hi, obs.infection[j] - extents.infection[1] - ij, _until_time(e.removal[j]) - ij)
    parent = _source(j, network)
    if parent !== nothing
      # Even if the parent moves with j, its removal stays put.
      l.moving[parent] || (lo = max(lo, e.infection[parent] - ij))
      hi = min(hi, _until_time(e.removal[parent]) - ij)
    end
    for child in children[j]
      l.moving[child] || (hi = min(hi, e.infection[child] - ij))
    end
  end
  _reset_line!(l, lo, hi)
  if length(group) > 1
    # Moving an endpoint by δ changes its exposure integral by at most
    # rate × |δ|. Include incident rates and both observation endpoints.
    l.translation_rate = abs(rates.initial.main) + abs(rates.initial.residual) +
                         abs(rates.final.main) + abs(rates.final.residual)
    for j in group
      l.translation_rate += rates.sparks[j] + rates.removal[j]
      for k in eachindex(e.infection)
        l.translation_rate += rates.pair[j,k] + rates.pair[k,j]
      end
    end
  end
  a, b = Inf, -Inf
  for k in eachindex(e.infection)
    i, r = e.infection[k], e.removal[k]
    if !l.moving[k] && isfinite(i)
      a, b = min(a, i), max(b, i)
    end
    if isfinite(r)
      a, b = min(a, r), max(b, r)
    end
  end
  for j in group
    ij = e.infection[j]
    l.slope = _add_rate(_add_rate(l.slope, rates.removal[j]), -rates.sparks[j])
    for k in eachindex(e.infection)
      ik = _until_time(e.infection[k])
      if l.moving[k]
        # The internal infection gap is fixed. Its contribution changes
        # only when that exposure ends at a fixed removal instead.
        if ij < ik && isfinite(e.removal[j])
          _after!(l, e.removal[j] - ik, rates.pair[j, k])
        end
      else
        _before!(l, ik - ij, rates.pair[j, k])
        rk = _until_time(e.removal[k])
        if ik - ij < hi && rk - ij > lo
          _after!(l, ik - ij, -rates.pair[k, j])
          _after!(l, rk - ij, rates.pair[k, j])
        end
      end
    end
  end
  return _endpoints!(l, rates, a, b, u, v)
end

function _add_segment!(line, left, right, slope, f)
  width = right - left
  width > 0.0 || return f
  s = slope.main + slope.residual
  # Evaluate each integral relative to its higher endpoint. Keep the
  # small difference between two large log masses until normalization.
  g = _add_rate(f, s * width)
  z = abs(s) * width
  scale = iszero(z) ? log(width) : log(-expm1(-z)) - log(abs(s))
  mass = _add_rate(s > 0 ? g : f, scale)
  isfinite(mass.main) && isfinite(mass.residual) ||
    throw(ArgumentError("Nonfinite SIR conditional mass"))
  push!(line.segments, _SIRSegment(left, right, s, mass))
  return g
end

function _segments!(line)
  sort!(line.knots; by=first)
  left, slope, f = line.lower, line.slope, _RateSum()
  for (right, change) in line.knots
    f = _add_segment!(line, left, right, slope, f)
    left = right
    slope = _add_rate(slope, change)
  end
  _add_segment!(line, left, line.upper, slope, f)
  return line
end

_log_difference(a::_RateSum, b::_RateSum) = (a.main - b.main) + (a.residual - b.residual)

# Draw the distance from the higher-density endpoint, so exp is evaluated
# only at nonpositive arguments, including for a very steep segment.
function _sir_displacement(rng, line)
  segments = line.segments
  isempty(segments) && return 0.0
  if length(segments) == 1
    segment = first(segments)
  else
    best = first(segments).logmass
    for s in segments
      _log_difference(s.logmass, best) > 0 && (best = s.logmass)
    end
    total = 0.0
    for s in segments
      total += exp(_log_difference(s.logmass, best))
    end
    u = rand(rng) * total
    segment = last(segments)
    for s in segments
      u -= exp(_log_difference(s.logmass, best))
      if u < 0.0
        segment = s
        break
      end
    end
  end
  lo, hi, slope = segment.left, segment.right, segment.slope
  width = hi - lo
  z = abs(slope) * width
  p = rand(rng)
  d = iszero(z) ? p * width : -log1p(p * expm1(-z)) / abs(slope)
  shift = slope > 0 ? hi - d : lo + d
  return line.lower < shift < line.upper ? shift : 0.0
end
