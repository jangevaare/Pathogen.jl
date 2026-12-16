"""
    BatchedEventMoves(σ=1.0; batches=1, batch_size=nothing, shift=false)

Update shuffled event times in batches using truncated normal proposals with
standard deviation `σ`. Set `batch_size` to cap the number of times in each batch
in place of specifying the number of batches. Zero batches skips these
proposals when `batch_size` is unspecified.

In a TN-ILM, `shift=true` also redraws a common offset of all finite dates
uniformly over its feasible interval. The shift leaves latent durations and
relative times fixed. It runs when the shift interval is finite and has
positive width, independently of the number of batches.
"""
struct BatchedEventMoves <: AbstractEventUpdate
  σ::Float64
  batches::Int
  batch_size::Union{Nothing, Int}
  shift::Bool

  function BatchedEventMoves(σ::Real=1.0; batches::Integer=1,
                             batch_size=nothing, shift::Bool=false)
    scale = Float64(σ)
    isfinite(scale) && scale >= 0.0 ||
      throw(ArgumentError("Event proposal scale must be finite and nonnegative"))
    0 <= batches <= typemax(Int) ||
      throw(ArgumentError("The number of event batches must be a nonnegative Int"))
    if batch_size !== nothing
      batch_size isa Integer && 1 <= batch_size <= typemax(Int) ||
        throw(ArgumentError("Event batch size must be a positive Int"))
      batch_size = Int(batch_size)
    end
    return new(scale, Int(batches), batch_size, shift)
  end
end

function _event_batch_count(move::BatchedEventMoves, n::Integer)
  n >= 0 || throw(ArgumentError("The number of events must be nonnegative"))
  return move.batch_size === nothing ? min(move.batches, n) : cld(n, move.batch_size)
end

function _shift_bounds(events::Events{T}, extents::EventExtents{T},
                       obs::EventObservations{T}) where T
  lower, upper = -Inf, Inf
  infection_min, infection_max = extents.infection
  for id in eachindex(events.infection)
    infection_time, infection_obs = events.infection[id], obs.infection[id]
    if isfinite(infection_time) && isfinite(infection_obs)
      lower = max(lower, infection_obs - infection_max - infection_time)
      upper = min(upper, infection_obs - infection_min - infection_time)
    end
    if events.exposure !== nothing
      exposure_time = events.exposure[id]
      if isfinite(infection_time) && isfinite(exposure_time)
        # This duration is constant along the shift, up to rounding.
        exposure_min, exposure_max = extents.exposure
        exposure_min <= infection_time - exposure_time <= exposure_max || return Inf, -Inf
      end
    end

    events.removal === nothing && continue
    removal_time = events.removal[id]
    isfinite(removal_time) || continue
    # Detection must precede removal even if the removal observation is missing.
    if isfinite(infection_obs)
      lower = max(lower, infection_obs - removal_time)
    end
    removal_obs = obs.removal[id]
    if isfinite(removal_obs)
      removal_min, removal_max = extents.removal
      lower = max(lower, removal_obs - removal_max - removal_time)
      upper = min(upper, removal_obs - removal_min - removal_time)
    end
  end
  # Event order and infectious source eligibility depend only on relative dates,
  # including the unchanged initial and absent transitions.
  return lower, upper
end

# The TwoSum residual gives the exact rounding error in a translated date.
# Equal errors just change the common offset. Unequal errors can matter
# even for a small relative change in a gap if the hazard is very large.
function _shift_residual(t, shift, x)
  d = x - t
  return (t - (x - d)) + (shift - d)
end

_small_shift_error(lo, hi, rate) = lo == hi || (hi - lo) * rate <= sqrt(eps(Float64))

# At fixed relative times we can use any one finite date as the remaining
# coordinate, with unit Jacobian. For TN-ILM, replay uses the initial state's
# event-rate fraction at the first finite date, then the same rates and
# inter-event gaps at every step. There is no endpoint survival term. The
# ordering also preserves all source weights, including with a network prior.
# Only the observation windows constrain the remaining coordinate, so its
# conditional density is uniform over their intersection.
function _shift_events(rng::AbstractRNG, events::Events{T}, extents::EventExtents{T},
                       obs::EventObservations{T, TNILM}, rate_bound=0.0) where T
  lower, upper = _shift_bounds(events, extents, obs)
  isfinite(lower) && isfinite(upper) && lower < upper && lower <= 0.0 <= upper ||
    return events
  u = rand(rng)
  width = upper - lower
  offset = isfinite(width) ? muladd(u, width, lower) : (1.0 - u) * lower + u * upper
  lower < offset < upper && offset != 0.0 || return events

  proposed = copy(events)
  original_dates = Dict{Float64, Float64}()
  lo, hi = Inf, -Inf
  changed = false
  for state in Iterators.drop(convert(Tuple, T), 1)
    dates = proposed[state]
    for id in eachindex(dates)
      time = dates[id]
      isfinite(time) || continue
      shifted = time + offset
      isfinite(shifted) || return events
      residual = _shift_residual(time, offset, shifted)
      lo, hi = min(lo, residual), max(hi, residual)
      # Addition is monotone, so a change in replay order requires a new
      # floating-point tie. Existing ties must map to the same date.
      isequal(get!(original_dates, shifted, time), time) || return events
      dates[id] = shifted
      changed |= shifted != time
    end
  end
  changed || return events
  _small_shift_error(lo, hi, rate_bound) || return events
  # A very large translation can also distort a short gap without a tie.
  # Such a draw no longer represents the same relative history.
  times = sort!(collect(keys(original_dates)))
  for k in 2:length(times)
    a, b = times[k-1], times[k]
    isapprox(b - a, original_dates[b] - original_dates[a]) || return events
  end
  # Rounding can move a translated date or duration outside its bounds.
  proposed_lower, proposed_upper = _shift_bounds(proposed, extents, obs)
  return proposed_lower <= 0.0 <= proposed_upper ? proposed : events
end
