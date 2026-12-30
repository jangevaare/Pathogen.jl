# Only use state-local updates for rates with a known dependency set.
# An unannotated callback can inspect any member of the roster.
_local_rate(r) = r isa Union{Real,AbstractVector,LocalRate}
_local_pair(r) = r isa Union{AbstractMatrix,LocalRate}
_local_pair(r::FactorizedRates) = _local_rate(r.recipient) && _local_rate(r.source)
_local_rate(r::SourceRates) = _local_rate(r.external) && _local_pair(r.pair)
_has_local_rates(m) = all(_local_rate, values(m.rates))

# Recover people whose acquisition hazards can change when j enters or
# leaves an infectious state. A missing list means all recipients.
function _reverse_support(r, n)
  if !(r isa SourceRates) || (r.candidates === nothing && _sparse_pairs(r.pair) === nothing)
    return nothing
  end
  # Count recipients first so even a large sparse network needs just
  # one backing array. Fill backwards to preserve roster order.
  offsets = zeros(Int,n+1)
  for i in 1:n, j in _candidates(r,i,1:n)
    j == i || (offsets[j] += 1)
  end
  cumsum!(offsets,offsets)
  people = Vector{Int}(undef,offsets[end])
  for i in n:-1:1, j in _candidates(r,i,1:n)
    j == i && continue
    people[offsets[j]] = i
    offsets[j] -= 1
  end
  return [view(people,offsets[j]+1:offsets[j+1]) for j in 1:n]
end

_recipients(reverse, states, j) = reverse === nothing ? eachindex(states) : reverse[j]

# Pool the full product for disjoint source and recipient states. Otherwise
# maintain explicit individual exit rates, including self-exclusion. Extreme
# factors also take that route so underflow agrees with the pair definition.
function _poolable(r, edge, graph, n)
  r isa SourceRates && r.pair isa FactorizedRates && r.candidates === nothing || return false
  edge.from in graph.infectious && return false
  lo, hi = sqrt(floatmin(Float64)), sqrt(floatmax(Float64)) / n
  normal(x) = x == 0 || lo <= x <= hi
  for weights in (r.pair.source, r.pair.recipient)
    if weights isa Real
      normal(weights) || return false
    elseif weights isa AbstractVector
      all(normal, weights) || return false
    else
      return false
    end
  end
  return true
end

function _configure!(table, m; refresh=false)
  table === nothing && return nothing
  if refresh || table.model !== m
    _has_local_rates(m) || return nothing
    n, ne = length(m.initial), length(m.graph.transitions)
    _resize_table!(table, n, ne)
    for (k, r) in enumerate(values(m.rates))
      table.reverse[k] = _reverse_support(r, n)
      table.pooled[k] = _poolable(r, m.graph.transitions[k], m.graph, n)
    end
    table.model = m
    table.edits = 0
  end
  return table
end

_slot(states, i, k) = length(states) * (k-1) + i

# Store the rounded individual hazard and its residual. Otherwise a small
# contribution can vanish in a large sum and stay lost when the largest
# source departs. The public rate columns still contain ordinary floats.
_renormalize(s::_RateSum) = _add_rate(_RateSum(s.main,0.0),s.residual)

function _exit_sum(r, m, p, i, states, period, indices=nothing)
  s = _renormalize(_add_exit(_RateSum(),m,p,states,period,r,i,1.0,indices))
  isfinite(s.main) && return s
  exact = _add_exit(zero(_ExactRate),m,p,states,period,r,i,1.0,indices)
  main = _checked_rate(exact)
  return _RateSum(main,Float64(exact - _ExactRate(main)))
end

function _fill_edge!(table, m, p, states, period, k, r, indices)
  n = length(states)
  from = m.graph.transitions[k].from
  base = table.total
  sources, recipients = _RateSum(), _RateSum()
  for i in 1:n
    slot = _slot(states, i, k)
    value, residual = 0.0, 0.0
    if r isa SourceRates && table.pooled[k]
      if states[i] in m.graph.infectious
        q = _individual_rate(r.pair.source, p, m.population, i, states, period)
        sources = _add_rate(sources, q)
      elseif states[i] === from
        s = _individual_rate(r.pair.recipient, p, m.population, i, states, period)
        recipients = _add_rate(recipients, s)
        residual = s # pooled slots store the recipient factor here
        value = _individual_rate(r.external, p, m.population, i, states, period)
      end
    elseif states[i] === from
      s = _exit_sum(r, m, p, i, states, period, indices)
      value, residual = s.main, s.residual
    end
    table.slot_residual[slot] = residual
    table.slots[slot] = table.slot_peak[slot] = value
    base = _add_rate(base, value)
  end
  table.source[k], table.recipient[k] = sources, recipients
  table.pool_peak[k] = (_value(sources), _value(recipients))
  table.total = base
end

function _fill_table!(table, m, p, work, period; sampling=false)
  table.blocks = sampling ? _exit_blocks(table,m) : nothing
  states, indices = work.states, work.infectious
  indices === nothing || _infectious_indices!(indices, states, m.graph.infectious)
  table.active = indices === nothing ? count(s -> s in m.graph.infectious, states) : length(indices)
  table.total = _RateSum()
  # Tuple dispatch keeps each transition's callback concrete.
  rates = values(m.rates)
  map(rates, ntuple(identity, Val(length(rates)))) do r, k
    _fill_edge!(table, m, p, states, period, k, r, indices)
  end
  return _reset_drift!(table)
end

function _reset_drift!(table)
  if !isfinite(_value(table.total))
    # The rounded leading sum can overflow before its compensation
    # has been added. On this rare path, check the exact binary sum.
    exact = sum(_ExactRate, table.slots)
    main = _checked_rate(exact)
    table.total = _RateSum(main, Float64(exact - _ExactRate(main)))
  end
  blocks = table.blocks
  blocks === nothing || _refresh_blocks!(table,blocks) || (table.blocks = nothing)
  table.jumps = 0
  table.total_peak = _value(table.total)
  return table
end

function _table_total(table)
  total = table.total
  for k in eachindex(table.pooled)
    table.pooled[k] || continue
    total = _add_rate(total, _value(table.source[k]) * _value(table.recipient[k]))
  end
  value = _value(total)
  return isfinite(value) ? _checked_rate(value) : _wide_table_total(table)
end

# An incoming contribution can overflow the leading sum even when
# the negative residual leaves room for it. Combine the original
# slots and both parts of each pool before rounding on this rare path.
function _wide_table_total(table)
  exact(pool) = _ExactRate(pool.main) + _ExactRate(pool.residual)
  combined = sum(_ExactRate, table.slots)
  for k in eachindex(table.pooled)
    table.pooled[k] || continue
    combined += exact(table.source[k]) * exact(table.recipient[k])
  end
  return _checked_rate(combined)
end

function _table_rate(table, m, p, states, period, i, k)
  states[i] === m.graph.transitions[k].from || return 0.0
  slot = _slot(states, i, k)
  value = table.slots[slot]
  if table.pooled[k]
    value += table.slot_residual[slot] * _value(table.source[k])
    if !isfinite(value)
      r = getproperty(m.rates, m.graph.transitions[k].name)
      return _hazard(r, m, p, i, states, period, nothing, nothing)
    end
  end
  return _checked_rate(value)
end

@inline function _set_slot!(table, states, i, k, rate, residual=0.0)
  slot = _slot(states,i,k)
  old = table.slot_residual[slot]
  table.slot_residual[slot] = residual
  if table.blocks !== nothing && table.pooled[k]
    _change_block!(table,table.blocks,i,k,old,residual,true)
  end
  previous = table.slots[slot]
  table.slot_peak[slot] = rate
  rate == previous && return
  table.slots[slot] = rate
  table.blocks === nothing || _change_block!(table,table.blocks,i,k,previous,rate)
  table.total = _add_rate(_add_rate(table.total, -previous), rate)
end

# Several moderate decreases can hide the same cancellation as a single
# large one. Compare with the largest value since the last fresh sum.
_cancellation(peak, new) = peak > 0 && new <= sqrt(eps(Float64)) * peak

function _update_factor(weights, pool, m, p, states, period, j, was, now)
  was == now && return pool
  weight = _individual_rate(weights, p, m.population, j, states, period)
  return _add_rate(pool, now ? weight : -weight)
end

function _pooled_jump!(table, m, p, states, period, k, r, j, was, now)
  from = m.graph.transitions[k].from
  previous, target = table.source[k], table.recipient[k]
  sources = _update_factor(r.pair.source, previous, m, p, states, period, j,
                           was in m.graph.infectious, now in m.graph.infectious)
  slot = _slot(states,j,k)
  weight = now === from ? _individual_rate(r.pair.recipient,p,m.population,j,states,period) : 0.
  recipients = _add_rate(target,weight-table.slot_residual[slot])
  source_peak, recipient_peak = table.pool_peak[k]
  if _cancellation(source_peak, _value(sources)) || _cancellation(recipient_peak, _value(recipients))
    # Recompute only the endangered sums, leaving the other edges alone.
    sources, recipients = _RateSum(), _RateSum()
    for i in eachindex(states)
      if states[i] in m.graph.infectious
        sources = _add_rate(sources, _individual_rate(r.pair.source, p, m.population, i, states, period))
      elseif states[i] === from
        recipients = _add_rate(recipients, _individual_rate(r.pair.recipient, p, m.population, i, states, period))
      end
    end
    source_peak = recipient_peak = 0.0
  end
  table.pool_peak[k] = (max(source_peak, _value(sources)), max(recipient_peak, _value(recipients)))
  table.source[k], table.recipient[k] = sources, recipients
  rate = now === from ? _individual_rate(r.external, p, m.population, j, states, period) : 0.0
  _set_slot!(table,states,j,k,rate,weight)
end


function _departing_rate(pair::AbstractMatrix, p, pop, i, j, states, period, was, now)
  return _pair_rate(pair, p, pop, i, j, states, period)
end

function _departing_rate(pair, p, pop, i, j, states, period, was, now)
  states[j] = was
  try
    return _pair_rate(pair, p, pop, i, j, states, period)
  finally
    states[j] = now
  end
end

function _update_edge!(table, m, p, states, period, k, r, j, was, now)
  from = m.graph.transitions[k].from
  if r isa SourceRates && table.pooled[k]
    _pooled_jump!(table, m, p, states, period, k, r, j, was, now)
    return nothing
  end
  # Each recipient can have multiple outgoing transitions. The moving
  # person's own exits are recalculated even in a noninfectious state.
  if was === from || now === from
    s = now === from ? _exit_sum(r, m, p, j, states, period) : _RateSum()
    _set_slot!(table,states,j,k,s.main,s.residual)
  end
  r isa SourceRates || return nothing
  before, after = was in m.graph.infectious, now in m.graph.infectious
  before || after || return nothing
  before && after && r.pair isa AbstractMatrix && return nothing
  recipients = _recipients(table.reverse[k], states, j)
  return _update_recipients!(table, m, p, states, period, k, r, j, was, now,
                             from, before, after, recipients)
end

# Specialize on the recipient collection before choosing the update.
function _update_recipients!(table, m, p, states, period, k, r, j, was, now,
                             from, before, after, recipients)
  update(mode) = _change_exposure!(table, m, p, states, period, k, r, j, was, now,
                                   from, mode, recipients)
  before || return update(Val(:arrive))
  after || return update(Val(:depart))
  return update(Val(:change))
end

# A state change may alter the pair rate even when both stages are
# infectious. Select which contributions to evaluate outside the loop.
function _change_exposure!(table, m, p, states, period, k, r, j, was, now,
                           from, ::Val{mode}, recipients) where mode
  before = mode !== :arrive
  after = mode !== :depart
  removed, added = _RateSum(), _RateSum()
  active = table.active
  slots, peaks, residuals = table.slots, table.slot_peak, table.slot_residual
  # Check the column once. The states lookup below checks each
  # recipient, including indices from sparse candidate lists.
  offset = (k - 1) * length(states)
  column = (offset + 1):(offset + length(states))
  checkbounds(slots, column)
  checkbounds(peaks, column)
  checkbounds(residuals, column)
  for i in recipients
    i != j && states[i] === from || continue
    # A local callback can distinguish two infectious stages.
    old = before ? _departing_rate(r.pair, p, m.population, i, j, states, period, was, now) : 0.0
    new = after ? _pair_rate(r.pair, p, m.population, i, j, states, period) : 0.0
    old == new && continue
    slot = offset + i
    previous = @inbounds slots[slot]
    residue = @inbounds residuals[slot]
    remaining = _add_rate(_RateSum(previous,residue), -old)
    peak = @inbounds peaks[slot]
    combined = _renormalize(_add_rate(remaining,new))
    rebuild = !isfinite(combined.main) ||
              (before && (_cancellation(peak,_value(remaining)) || _value(remaining) < 0))
    result = if active == 0
      # After the last departure no roundoff can support another infection.
      _RateSum(_individual_rate(r.external, p, m.population, i, states, period), 0.0)
    elseif rebuild
      _exit_sum(r, m, p, i, states, period)
    else
      combined
    end
    value = result.main
    @inbounds residuals[slot] = result.residual
    @inbounds slots[slot] = value
    table.blocks === nothing || _change_block!(table,table.blocks,i,k,previous,value)
    @inbounds peaks[slot] = active == 0 || rebuild ? value : max(peak, value)
    removed = _add_rate(removed, previous)
    added = _add_rate(added, value)
  end
  # Keep both sums compensated. A rounded rate difference can erase
  # the remaining pressure after a dominant source leaves.
  total = _add_rate(_add_rate(table.total, -removed.main), added.main)
  table.total = _add_rate(_add_rate(total, -removed.residual), added.residual)
  return nothing
end

function _table_jump!(table, m, p, states, period, i, edge)
  table.active += (edge.to in m.graph.infectious) - (edge.from in m.graph.infectious)
  states[i] = edge.to
  rates = values(m.rates)
  map(rates, ntuple(identity, Val(length(rates)))) do r, k
    _update_edge!(table, m, p, states, period, k, r, i, edge.from, edge.to)
  end
  table.jumps += 1
  # Bound accumulated roundoff on long recurring paths. Summing slots
  # does not revisit any pair hazards.
  total = _value(table.total)
  if !isfinite(total) || table.jumps >= max(32, length(states)) || _cancellation(table.total_peak, total)
    table.total = foldl(_add_rate, table.slots; init=_RateSum())
    _reset_drift!(table)
  else
    table.total_peak = max(table.total_peak, total)
  end
  return nothing
end

_last_jump_id(h::History) = isempty(h.events) ? 0 : last(h.events).id

# Incremental replay has no dependency on previously accepted path scores.
# Build anew at each period boundary and whenever parameters change.
function _sweep_logdensity!(work, m, h, p, table; record=nothing, score=true)
  last_id = _last_jump_id(h)
  if m.conditioning === :first_event && last_id == 0
    return 0.0
  end
  _reset!(work, m)
  states = work.states
  time, stop = m.window
  first_jump = m.conditioning === :first_event
  # Legacy graph histories start with the rate at the first event.
  # No hazard or survival in any preceding period enters the score.
  period = first_jump && h isa History ? _period(m, first(h.events).time) : 1
  _fill_table!(table, m, p, work, period)
  ll = 0.0
  for e in h
    if !(time < e.time <= stop)
      m.conditioning === :first_event && h.ties === :course &&
        time == e.time && time > m.window[1] || return -Inf
    end
    while _next_change(m, period) <= e.time
      boundary = m.changes[period]
      first_jump || (ll -= _table_total(table) * (boundary - time))
      time = boundary
      period += 1
      _fill_table!(table, m, p, work, period)
    end
    i, k = e.individual, m.graph.index[e.transition]
    if record !== nothing && m.graph.transitions[k].acquisition
      push!(record, i)
    end
    if score
      rate = _table_rate(table, m, p, states, period, i, k)
      rate > 0 || return -Inf
      total = _table_total(table)
      ll += first_jump ? _first_jump(rate, total) : log(rate) - total * (e.time - time)
      isfinite(ll) || return -Inf
    end
    first_jump = false
    time = e.time
    # The final event can leave the graph in a state whose outgoing
    # rates have no role in this history. Keep tied predecessors intact.
    if (m.conditioning === :first_event || time == stop) && e.id == last_id
      return ll
    end
    _table_jump!(table, m, p, states, period, i, m.graph.transitions[k])
  end
  m.conditioning === :first_event && return ll
  while time < stop
    next = min(stop, _next_change(m, period))
    ll -= _table_total(table) * (next - time)
    time = next
    period += 1
    time < stop && _fill_table!(table, m, p, work, period)
  end
  return ll
end

function _draw_table_exit(rng, table, m, p, states, period, total)
  threshold = rand(rng) * total
  first = 1
  if table.blocks !== nothing
    threshold, first = _find_exit_block(table,table.blocks,threshold)
  end
  if !any(table.pooled)
    # Slots are in transition-major order, with zero for ineligible
    # people. Only pooled edges require an additional source total.
    slots = table.slots
    n = length(states)
    for index in first:length(slots)
      threshold -= slots[index]
      threshold < 0 && return mod1(index,n), cld(index,n)
    end
    # The compensated total can exceed the sum of the rounded slots.
    index = findlast(>(0.),slots)
    isnothing(index) && error("Positive total hazard without an eligible jump")
    return mod1(index,n), cld(index,n)
  end
  n = length(states)
  for k in cld(first,n):length(table.pooled)
    for i in mod1(first,n):n
      threshold -= _table_rate(table,m,p,states,period,i,k)
      threshold < 0 && return i,k
    end
    first = 1
  end
  # Use the last positive exit if the rounded subtotals left a gap.
  for k in reverse(eachindex(table.pooled)), i in n:-1:1
    _table_rate(table,m,p,states,period,i,k) > 0 && return i,k
  end
  error("Positive total hazard without an eligible jump")
end
