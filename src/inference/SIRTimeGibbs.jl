"""
    SIRTimeGibbs(; link_rate=Inf, reversals=0)

Pass in place of the event standard deviation in `iterate!` for an SIR
TN-ILM with no network prior. Draw each finite infection and removal time
conditional on the current parents. The risk step also conditions on these
parents. The sweep ends with the usual full network redraw.

A finite `link_rate` adds a joint shift of infection dates in each group
connected by parent edges with transmission rate at least `link_rate`
(in inverse time units). Individual draws still change the gaps within
groups. Initial infections stay fixed.

Set `reversals` to the number of attempts per sweep to exchange a parent
and child's infection dates and reverse their transmission. This can
change which person was infected first when their windows overlap.

Requires finite, nonnegative delay bounds and time-independent, finite,
nonnegative rates for every possible source and recipient. The set of
observed events stays fixed during the update. Omit `event_batches` for this update.

For a graph fit use `moves=(SIRTimeGibbs(),)` in a TNILM or wrap the
schedule in [`WithSources`](@ref) for an ILM with decomposed rates.
The graph must be a susceptible → infectious → removed chain, with
any state and transition names. Requires local, time-independent rates,
no network prior and only hard [`EventWindow`](@ref) constraints.
Both fixed follow-up and first-jump conditioning are supported. This
schedule uses a dense scratch table. Include a path move if counts
are unknown and a parameter move if any parameters are uncertain.

See [One uncertain date](@ref) for earlier conditional date updates,
including the first infection in
[O’Neill and Roberts (1999)](https://doi.org/10.1111/1467-985X.00125).
The linked shifts and reversals are separate steps in this sweep.
"""
struct SIRTimeGibbs
  link_rate::Float64
  reversals::Int
  function SIRTimeGibbs(; link_rate::Real=Inf, reversals::Integer=0)
    link_rate >= 0 || throw(ArgumentError("The link rate must be nonnegative"))
    reversals >= 0 || throw(ArgumentError("The number of reversals must be nonnegative"))
    return new(Float64(link_rate), Int(reversals))
  end
end

function _sir_plan(rng, m, e, condition_on_network, event_batches)
  condition_on_network || throw(ArgumentError("SIRTimeGibbs requires condition_on_network=true"))
  event_batches === nothing || throw(ArgumentError("Omit event_batches with SIRTimeGibbs"))
  m.transmission_network_prior === nothing ||
    throw(ArgumentError("SIRTimeGibbs does not support a network prior"))
  for bounds in (m.event_extents.infection, m.event_extents.removal)
    0 <= bounds[1] <= bounds[2] && isfinite(bounds[2]) ||
      throw(ArgumentError("SIRTimeGibbs requires finite nonnegative delay bounds"))
  end
  # Replay starts from the supplied states. The integrated hazard uses
  # event dates, so the two descriptions of the initial risk set must agree.
  for i in eachindex(m.starting_states)
    initial = m.starting_states[i]
    infected, removed = e.infection[i], e.removal[i]
    valid = if initial == State_S
      (isnan(infected) && isnan(removed)) ||
        (isfinite(infected) && (isnan(removed) || (isfinite(removed) && infected <= removed)))
    elseif initial == State_I
      infected == -Inf && (isnan(removed) || isfinite(removed))
    else
      initial == State_R && infected == removed == -Inf
    end
    valid || throw(ArgumentError("SIR event dates do not match starting state for individual $i"))
  end
  return (findall(isfinite, e.infection), shuffle!(rng, findall(isfinite, e.removal)))
end

# Use only the fixed rates and parents to form the groups. Choosing them
# by current gaps or slack would also change the reverse proposal.
function _infection_groups(infections, events, network, children, rates, threshold)
  groups = [[i] for i in infections]
  isfinite(threshold) || return groups
  for id in infections
    source = _source(id, network)
    if source !== nothing && isfinite(events.infection[source]) &&
       rates.pair[source, id] >= threshold
      continue
    end
    group = [id]
    k = 1
    while k <= length(group)
      parent = group[k]
      for child in children[parent]
        rates.pair[parent, child] >= threshold && push!(group, child)
      end
      k += 1
    end
    length(group) > 1 && push!(groups, group)
  end
  return groups
end

# Conditional on a parent for each infection, with no additional network
# prior, the total infection rate at a jump cancels its denominator in the
# parent probability. All selected jump rates are constant on legal times.
# Thus only the integrated total hazard from the first to the last finite
# event varies. Its negative is piecewise linear in a date displacement.

const _SIR_RATE_ERROR = "SIR time updates need finite nonnegative rates"

function _sir_rate(x)
  x = Float64(x)
  isfinite(x) && x >= 0 || throw(ArgumentError(_SIR_RATE_ERROR))
  return x
end

# The replay cache stores only some pairs. An infection can move past
# another infection, making a previously unused directed rate relevant.
function _sir_rates(rf::RiskFunctions{SIR}, rp, pop, e::Events{SIR}, cache=nothing)
  spark(i) = rf.sparks(rp.sparks, pop, i)
  recover(i) = rf.removal(rp.removal, pop, i)
  susceptibility(i) = rf.susceptibility(rp.susceptibility, pop, i)
  candidates(i) = eachindex(e.infection)
  function contribution(i, j, scale)
    w = cache === nothing ? nothing : cache.internal[j, i]
    if w === nothing
      w = _sir_rate(scale * rf.infectivity(rp.infectivity, pop, i, j) *
                    rf.transmissibility(rp.transmissibility, pop, j))
      cache === nothing || (cache.internal[j, i] = w)
    end
    return w
  end
  return _sir_table(e, spark, recover, susceptibility, candidates, contribution, :legacy)
end

function _sir_table(e, spark, recover, susceptibility, candidates, contribution, conditioning)
  n = individuals(e)
  sparks, removal, pair = zeros(n), zeros(n), zeros(n, n)
  initial, final = _RateSum(), _RateSum()
  for j in 1:n
    if !isnan(e.infection[j]) && e.removal[j] != -Inf
      removal[j] = _sir_rate(recover(j))
      e.infection[j] == -Inf && (initial = _add_rate(initial, removal[j]))
      isnan(e.removal[j]) && (final = _add_rate(final, removal[j]))
    end
  end
  for i in 1:n
    e.infection[i] == -Inf && continue
    sparks[i] = _sir_rate(spark(i))
    initial = _add_rate(initial, sparks[i])
    isnan(e.infection[i]) && (final = _add_rate(final, sparks[i]))
    scale = susceptibility(i)
    for j in candidates(i)
      (j == i || isnan(e.infection[j]) || e.removal[j] == -Inf) && continue
      w = pair[j, i] = _sir_rate(contribution(i, j, scale))
      e.infection[j] == -Inf && (initial = _add_rate(initial, w))
      if isnan(e.infection[i]) && isnan(e.removal[j])
        final = _add_rate(final, w)
      end
    end
  end
  return (sparks=sparks, removal=removal, pair=pair, initial=initial, final=final, conditioning=conditioning)
end

# Draw a single date in absolute time. Subtracting a very distant
# current date and adding it back could erase a short waiting time.
# Multiple infections instead share a single displacement.
mutable struct _SIRLine
  lower::Float64
  upper::Float64
  slope::_RateSum
  knots::Vector{Tuple{Float64,Float64}}
  segments::Vector{_TimeSegment}
  moving::BitVector
  bounds::Vector{Tuple{Float64,Float64}}
  translation_rate::Float64
end
_SIRLine(n) = _SIRLine(-Inf, Inf, _RateSum(), Tuple{Float64,Float64}[],
                       _TimeSegment[], falses(n), fill((-Inf, Inf), n), 0.0)

function _reset_line!(line, lo, hi, current)
  isfinite(lo) && isfinite(hi) && lo <= current <= hi ||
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

# Only the first-jump convention removes survival up to the first
# and after the last event. Fixed follow-up keeps both integrals.
function _endpoints!(line, rates, first_fixed, last_fixed, first_moving, last_moving)
  rates.conditioning === :fixed && return _segments!(line)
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
  lower, upper = _removal_report_bounds(id, extents, obs)
  lower = max(lower, e.infection[id])
  for child in children[id]
    lower = max(lower, e.infection[child])
  end
  _reset_line!(l, lower, upper, e.removal[id])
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
    _before!(l, _until_time(i), -rates.pair[id, k])
  end
  return _endpoints!(l, rates, a, b, 0.0, 0.0)
end

# Move one or more infection dates together, leaving all removals fixed.
function _sir_line!(l, rates, e, extents, obs, network, children, group)
  fill!(l.moving, false)
  for j in group
    l.moving[j] = true
  end
  current = length(group) == 1 ? e.infection[first(group)] : 0.0
  lo, hi = -Inf, Inf
  u, v = Inf, -Inf
  for j in group
    ij = e.infection[j] - current
    u, v = min(u, ij), max(v, ij)
    lower, upper = _onset_bounds(j, extents, obs)
    upper = min(upper, _until_time(e.removal[j]))
    parent = _source(j, network)
    if parent !== nothing
      # Even if the parent moves with j, its removal stays put.
      l.moving[parent] || (lower = max(lower, e.infection[parent]))
      upper = min(upper, _until_time(e.removal[parent]))
    end
    for child in children[j]
      l.moving[child] || (upper = min(upper, e.infection[child]))
    end
    l.bounds[j] = (lower, upper)
    lo, hi = max(lo, lower - ij), min(hi, upper - ij)
  end
  _reset_line!(l, lo, hi, current)
  # Bound the log density error from rounding a group translation.
  l.translation_rate = rates.initial.main + rates.final.main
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
    ij = e.infection[j] - current
    l.slope = _add_rate(_add_rate(l.slope, rates.removal[j]), -rates.sparks[j])
    l.translation_rate += rates.removal[j] + rates.sparks[j]
    for k in eachindex(e.infection)
      j == k && continue
      ik = _until_time(e.infection[k])
      l.translation_rate += rates.pair[j, k] + rates.pair[k, j]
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

function _wide_sir_segments!(line)
  pieces = _TimePiece[]
  left, slope = line.lower, line.slope
  for (right, change) in line.knots
    left < right && push!(pieces, _TimePiece(left, right, slope, 0.0, 0.0, 0.0))
    left, slope = right, _add_rate(slope, change)
  end
  left < line.upper && push!(pieces, _TimePiece(left, line.upper, slope, 0.0, 0.0, 0.0))
  line.segments = _wide_time_segments(pieces, zeros(length(pieces)))
  return line
end

function _segments!(line)
  sort!(line.knots; by=first)
  left, slope, f = line.lower, line.slope, _RateSum()
  for (right, change) in line.knots
    f = _add_segment!(line.segments, left, right, slope, f)
    f === nothing && return _wide_sir_segments!(line)
    left = right
    slope = _add_rate(slope, change)
  end
  _add_segment!(line.segments, left, line.upper, slope, f) === nothing &&
    return _wide_sir_segments!(line)
  return line
end

_draw_sir_time(rng, line) = _draw_conditional_time(rng, line.segments, (line.lower, line.upper))

_set_sir_time!(e, line, id::Int, date) = (e.removal[id] = date)

function _set_sir_time!(e, line, group, draw)
  if length(group) == 1
    e.infection[first(group)] = draw
    return
  end
  shift = draw
  lo, hi = Inf, -Inf
  for (j, id) in enumerate(group)
    t = e.infection[id]
    x = t + shift
    # Check the absolute limits. Reconstructing them from a displacement
    # can round a date onto a parent or observation boundary.
    lower, upper = line.bounds[id]
    lower < x < upper && x != t || return
    # TwoSum recovers the rounding error of each addition. Unequal errors
    # can change a fixed gap enough to matter for very large rates.
    d = x - t
    residual = (t - (x - d)) + (shift - d)
    lo, hi = min(lo, residual), max(hi, residual)
    for k in 1:j-1
      other = e.infection[group[k]]
      # Signed zeros can tie numerically while sorting in a different order.
      t == other && !isequal(t, other) && return
      isapprox(x - (other + shift), t - other) || return
    end
  end
  hi != lo && (hi - lo) * line.translation_rate > sqrt(eps(Float64)) && return
  for id in group
    e.infection[id] += shift
  end
end

function _sir_times(rng, move, m, rp, events, network, cache, plan, mc)
  infections, removals = plan
  isempty(infections) && isempty(removals) && return events
  e = copy(events)
  rates = _sir_rates(m.risk_functions, rp, m.population, e, cache)
  return _sir_sweep!(rng, move, m, e, network, rates, infections, removals, mc)
end

# A continuous draw can round exactly onto an existing jump. Check
# actual dates too, since not all events cause a change of slope.
_sir_collision(e, line, id::Int, t) = any(==(t), e.infection) || any(==(t), e.removal)
function _sir_collision(e, line, group, draw)
  for i in group
    t = length(group) == 1 ? draw : e.infection[i] + draw
    for j in eachindex(e.infection)
      (t == e.removal[j] || (!line.moving[j] && t == e.infection[j])) && return true
    end
  end
  return false
end

function _sir_sweep!(rng, move, m, e, network, rates, infections, removals, mc; strict=false)
  children = _children(network)
  line = _SIRLine(individuals(e))
  groups = _infection_groups(infections, e, network, children, rates, move.link_rate)
  shuffle!(rng, groups)
  for steps in (removals, groups), step in steps
    started = time_ns()
    first_date = step isa Integer ? e.removal[step] : e.infection[first(step)]
    _sir_line!(line, rates, e, m.event_extents, m.event_observations, network, children, step)
    draw = _draw_sir_time(rng, line)
    if strict && draw !== nothing && _sir_collision(e, line, step, draw)
      draw = nothing
    end
    draw === nothing || _set_sir_time!(e, line, step, draw)
    date = step isa Integer ? e.removal[step] : e.infection[first(step)]
    label = step isa Integer ? "Removal" : length(step) == 1 ? "Infection" : "Linked shift"
    mc === nothing || _tally!(mc, label, :gibbs, true, first_date != date, started; feasible=draw !== nothing)
  end
  if move.reversals > 0 && !isempty(infections)
    _sir_reversals!(rng, m, e, network, rates, infections, move.reversals, mc)
  end
  return e
end
