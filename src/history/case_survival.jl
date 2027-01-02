# The survival integral for j -> i is the pair rate times the overlap
# of j's infectious interval with i's susceptible interval. Only one
# row and/or column changes. First-event conditioning omits the wait
# to the earliest acquisition. The final removed state has no exits.
function _case_survival(d,rates,i,acquire,onset,old,new,targets=nothing)
  lo,hi = minmax(old,new)
  delta = new-old
  value = 0.0
  if acquire
    # Waiting for the first event is absent from a conditioned target.
    # Split that interval off before multiplying. Subtracting two totals
    # afterwards can lose all the other rates beside one dominant spark.
    if rates.first_event && lo <= minimum(d.acquired)
      other_time,other_rate = Inf,_RateSum()
      for j in eachindex(d.acquired)
        i == j && continue
        other_time = min(other_time,d.acquired[j])
        other_rate = _add_rate(other_rate,rates.outside[j])
      end
      boundary = clamp(other_time,lo,hi)
      value += delta*rates.progression[i] + sign(delta)*(
        (boundary-lo)*_value(other_rate) - (hi-boundary)*rates.outside[i])
    else
      value += delta*(rates.progression[i]-rates.outside[i])
    end
    incoming = 0.0
    @inbounds @simd for j in eachindex(d.onset)
      width = clamp(d.removed[j],lo,hi)-clamp(d.onset[j],lo,hi)
      incoming += rates.pair[j,i]*width
    end
    value -= copysign(incoming,delta)
  end
  if onset || !acquire
    outgoing = 0.0
    recipients = targets === nothing ? eachindex(d.acquired) :
                  onset ? targets.onset[i] : targets.exit[i]
    @inbounds @simd for k in recipients
      j = Int(k)
      width = clamp(d.acquired[j],lo,hi)-lo
      outgoing += rates.pair[i,j]*width
    end
    change = copysign(outgoing,delta) + rates.recovery[i]*delta
    value += onset ? change - rates.progression[i]*delta : -change
  end
  return value
end

# A sweep can sum n small pressures next to one large pressure before
# subtracting nearly equal terms. Allow for that accumulation as well
# as the precision of a single term. This guard is off on ordinary
# case series. The slow path still visits just one row and column.
# The threshold corresponds to n * |score| * eps() reaching 2^-23.
_wide_case_sum(score,n) = abs(score)*n >= 2.0^29

# A large total can come from many ordinary pairs over a long study.
# One date affects at most a row and a column, one progression and
# removal, and (at the first acquisition) all external hazards. Bound
# the absolute change before cancellation using the full report width.
function _wide_case_pass(score,limits,rates)
  n = length(rates.outside)
  _wide_case_sum(score,n) || return false
  width = maximum(w -> last(w)-first(w),values(limits);init=0.)
  pressure = sum(rates.outside) + maximum(rates.progression) +
             maximum(rates.recovery) + 2n*maximum(rates.pair)
  bound = width*pressure
  return !isfinite(bound) || _wide_case_sum(bound,n)
end

function _wide_case_survival(m,p,d,rates,roles,i,acquire,onset,old,new)
  lo,hi = minmax(old,new)
  span(a,b) = _ExactRate(b)-_ExactRate(a)
  width = span(lo,hi)
  zero_rate = zero(_ExactRate)
  total = zero_rate
  risk = getproperty(m.rates,roles.acquisition.name)
  states = fill(roles.onset.to,length(m.initial))
  local_rate(r,j) = _add_individual_exit(zero_rate,r,p,m.population,j,states,1,1.)
  pair(recipient,source) =
    _add_pair_exit(zero_rate,risk.pair,p,m.population,recipient,source,states,1,1.)
  if acquire
    boundary = lo
    if rates.first_event && lo <= minimum(d.acquired)
      fill!(states,roles.acquisition.from)
      other,pressure = Inf,zero_rate
      for j in eachindex(states)
        i == j && continue
        other = min(other,d.acquired[j])
        pressure += local_rate(risk.external,j)
      end
      boundary = clamp(other,lo,hi)
      total += span(lo,boundary)*pressure
      fill!(states,roles.onset.to)
    end
    states[i] = roles.acquisition.from
    total -= span(boundary,hi)*local_rate(risk.external,i)
    for j in eachindex(states)
      iszero(rates.pair[j,i]) && continue
      a,b = clamp(d.onset[j],lo,hi),clamp(d.removed[j],lo,hi)
      a < b && (total -= span(a,b)*pair(i,j))
    end
  end
  if acquire != onset
    states[i] = roles.onset.from
    progression = local_rate(getproperty(m.rates,roles.onset.name),i)
    total += (acquire ? width : -width)*progression
  end
  if onset || !acquire
    states[i] = roles.onset.to
    sign = onset ? 1 : -1
    if roles.removal !== nothing
      total += sign*width*local_rate(getproperty(m.rates,roles.removal.name),i)
    end
    for j in eachindex(states)
      iszero(rates.pair[i,j]) && continue
      b = clamp(d.acquired[j],lo,hi)
      lo < b || continue
      states[j] = roles.acquisition.from
      total += sign*span(lo,b)*pair(j,i)
      states[j] = roles.onset.to
    end
  end
  return Float64(new > old ? total : -total)
end

# If the earliest possible onset of i is no earlier than j's latest
# acquisition, their exposure is always zero. A complete roster fixes
# membership, so these lists last as long as the report windows. Keep
# roster order for the rate table. Sparse or named support stays intact.
function _exposure_pairs(model,limits,roles,earliest,latest)
  n = length(earliest)
  128 <= n <= 1024 || return nothing,nothing
  r = getproperty(model.rates,roles.acquisition.name)
  r.candidates === nothing && _sparse_pairs(r.pair) === nothing || return nothing,nothing
  count(isfinite,earliest) >= n÷3 || return nothing,nothing
  # Limit each table to n²/2 entries. Without removals we keep
  # only the incoming table. SI also has a separate window shortcut.
  incoming = [UInt16[] for _ in 1:n]
  endpoints = if roles.removal === nothing
    nothing
  else
    (onset=[UInt16[] for _ in 1:n],exit=[UInt16[] for _ in 1:n])
  end
  remaining = n*n÷2
  for i in 1:n
    earliest[i] == Inf && continue
    exit = endpoints === nothing ? Inf : first(get(limits,(i,roles.removal.name),(Inf,Inf)))
    for j in 1:n
      i != j && earliest[i] < latest[j] || continue
      remaining == 0 && return nothing,nothing
      remaining -= 1
      push!(incoming[j],i)
      if endpoints !== nothing
        push!(endpoints.onset[i],j)
        exit < latest[j] && push!(endpoints.exit[i],j)
      end
    end
  end
  return incoming,endpoints
end

# In SI the acquisition and infectious onset are the same date. Two
# disjoint report windows fix the waiting-time slope for that pair.
# Store only the indices of pairs whose order could still change.
function _si_windows(limits,roles,initial)
  n = length(initial)
  roles.acquisition === roles.onset && roles.removal === nothing || return nothing
  128 <= n <= 1024 || return nothing
  entry = roles.acquisition.from
  bounds = [initial[i] === entry ? get(limits,(i,roles.acquisition.name),(Inf,Inf)) :
            (-Inf,-Inf) for i in 1:n]
  lower,upper = first.(bounds),last.(bounds)
  count(i -> lower[i] < upper[i],1:n) >= n÷3 || return nothing
  # Stop if most moves still require a long scan. Limit the new
  # lists to at most n²/4 two-byte indices per prepared pass.
  remaining = n*n÷4
  overlap = [UInt16[] for i in 1:n]
  for (i,(lo,hi)) in enumerate(bounds)
    lo < hi || continue
    for j in 1:n
      lo < upper[j] && lower[j] < hi || continue
      remaining == 0 && return nothing
      push!(overlap[i],j)
      remaining -= 1
    end
  end
  return (;lower,upper,overlap,early=zeros(n),late=zeros(n))
end

# Each fixed pair j → i contributes to the incoming pressure on i
# and the outgoing pressure from j for the entire date displacement.
function _fixed_pressures!(windows,pair)
  windows === nothing && return nothing
  (;lower,upper,early,late) = windows
  fill!(late,0.)
  for i in eachindex(lower)
    total = 0.
    @inbounds @simd for j in eachindex(upper)
      value = ifelse(upper[j] <= lower[i],pair[j,i],0.)
      total += value
      late[j] += value
    end
    early[i] = total
  end
  all(isfinite,late) && all(isfinite,early) || return nothing
  return windows
end

function _si_survival(d,rates,windows,i,old,new)
  lo,hi = minmax(old,new)
  incoming = windows.early[i]*(hi-lo)
  outgoing = windows.late[i]*(hi-lo)
  @inbounds @simd for index in windows.overlap[i]
    j = Int(index)
    t = clamp(d.acquired[j],lo,hi)
    incoming += rates.pair[j,i]*(hi-t)
    outgoing += rates.pair[i,j]*(t-lo)
  end
  delta = new-old
  return -delta*rates.outside[i] - copysign(incoming,delta) + copysign(outgoing,delta)
end
