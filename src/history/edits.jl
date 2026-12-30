# Compare the proposed path with the accepted one over their union of
# event times. Keep two state vectors and the people in different states.
# The signed rate is the old total minus the new total, so integrating
# it adds the proposed log survival minus the accepted log survival.
function _changed_exits(total, m, p, states, different, period, from, r, reverse, sign)
  for i in different
    states[i] === from || continue
    total = _add_exit(total, m, p, states, period, r, i, sign)
  end
  r isa SourceRates || return total
  # Include never-infected bystanders. Changed recipients already entered
  # above, with every source, so they must not be counted a second time.
  for j in different
    states[j] in m.graph.infectious || continue
    for i in _recipients(reverse, states, j)
      states[i] === from && !(i in different) || continue
      total = _add_pair_exit(total, r.pair, p, m.population, i, j, states, period, sign)
    end
  end
  return total
end

# Julia specializes tuple folds for up to 32 entries. On larger
# graphs iterate normally and look up a single jump directly.
const _EDIT_TUPLE_LIMIT = 32

# Model rates follow graph order but may mix constants, callbacks and
# decomposed hazards. Keep the concrete types on small graphs and the
# order of additions to the compensated sum on all graphs.
@inline function _fold_edit_rates(f, m, initial)
  if length(m.rates) > _EDIT_TUPLE_LIMIT
    result = initial
    for (k,r) in enumerate(values(m.rates))
      result = f(result,k,r)
    end
    return result
  end
  result, _ = foldl(values(m.rates); init=(initial,1)) do (value,k), r
    return f(value,k,r), k + 1
  end
  return result
end

function _exit_difference(m, p, left, right, different, period, table)
  return _fold_edit_rates(m, _RateSum()) do total, k, r
    from = m.graph.transitions[k].from
    reverse = table.reverse[k]
    total = _changed_exits(total, m, p, left, different, period, from, r, reverse, 1.0)
    return _changed_exits(total, m, p, right, different, period, from, r, reverse, -1.0)
  end
end

# When the same person jumps in both paths, the only changes to the
# difference in exits are pairs between that person and a changed person.
# Explicit candidate lists may exclude pairs for which the callback is undefined.
function _incident_pairs(total, m, p, states, different, period, from, r, j, sign)
  receives = states[j] === from
  sends = states[j] in m.graph.infectious
  receives || sends || return total
  for i in different
    if receives && states[i] in m.graph.infectious &&
       (r.candidates === nothing || i in r.candidates[j])
      total = _add_pair_exit(total, r.pair, p, m.population, j, i, states, period, sign)
    end
    if sends && states[i] === from && (r.candidates === nothing || j in r.candidates[i])
      total = _add_pair_exit(total, r.pair, p, m.population, i, j, states, period, sign)
    end
  end
  return total
end

function _incident_difference(total, m, p, left, right, different, period, j, sign)
  return _fold_edit_rates(m, total) do value, k, r
    r isa SourceRates || return value
    from = m.graph.transitions[k].from
    value = _incident_pairs(value, m, p, left, different, period, from, r, j, sign)
    return _incident_pairs(value, m, p, right, different, period, from, r, j, -sign)
  end
end

function _edited_rate!(m, p, states, event, period)
  i = event.individual
  mark = _transition_index(m.graph, event.transition)
  edge = m.graph.transitions[mark]
  states[i] === edge.from || return 0.0
  rate = if length(m.rates) > _EDIT_TUPLE_LIMIT
    _hazard(getproperty(m.rates,event.transition), m, p, i, states, period, nothing, nothing)
  else
    _fold_edit_rates(m, 0.0) do value, k, r
      k == mark ? _hazard(r, m, p, i, states, period, nothing, nothing) : value
    end
  end
  states[i] = edge.to
  return rate
end

_edited_jump!(m, p, states, e, period) = log(_edited_rate!(m, p, states, e, period))

function _mark_difference!(different, left, right, i)
  if left[i] === right[i]
    delete!(different, i)
  else
    push!(different, i)
  end
end

# Conditioning on the first jump cancels its total hazard only if both
# histories start scoring at the same time. The last jump ends exposure.
function _same_scoring_window(m, old, new)
  m.conditioning === :fixed && return true
  return !isempty(old.events) && !isempty(new.events) &&
         first(old.events).time == first(new.events).time &&
         last(old.events).time == last(new.events).time
end

# In coefficient mode a single monomial can have zero pressure even at
# an observed jump. Save its raw value and return only the signed change
# in the integral. In target mode, include the log jump ratio as usual.
function _edit_delta(m, p, current, proposed, table, edited, record=nothing)
  old, new = current.events, proposed.events
  a = 1
  while a <= min(length(old), length(new)) && old[a] === new[a]
    a += 1
  end
  record === nothing || copyto!(record.new, 1, record.old, 1, a-1)
  a > max(length(old), length(new)) && return 0.0
  last_old, last_new = length(old), length(new)
  while min(last_old, last_new) >= a && old[last_old] === new[last_new]
    last_old -= 1
    last_new -= 1
  end
  left = copy(current.initial)
  for j in 1:a-1
    e = old[j]
    left[e.individual] = transition(m.graph, e.transition).to
  end
  b = a
  right = copy(left)
  different = BitSet()
  time = a > 1 ? old[a-1].time : m.window[1]
  period = _period(m, time)
  delta = _RateSum()
  slope = _RateSum()
  updates = 0
  sourced = ntuple(k -> getfield(m.rates,k) isa SourceRates, Val(length(m.rates)))
  stop = m.conditioning === :first_event ? last(old).time : m.window[2]
  while time < stop
    t_old = a > length(old) ? Inf : old[a].time
    t_new = b > length(new) ? Inf : new[b].time
    change = _next_change(m, period)
    boundary = min(t_old, t_new, change, stop)
    if !isempty(different)
      delta = _exposure_difference(delta, slope.main, -slope.residual, boundary - time)
    end
    time = boundary
    change == time && (period += 1)
    same = t_old == time && t_new == time && old[a] === new[b]
    refresh = true
    if same
      e = old[a]
      j = e.individual
      previous = _value(slope)
      # The last jump still needs its rate, but no exits after follow-up.
      track = time < stop && !isempty(different) && change != time && updates < 32
      if track
        slope = _incident_difference(slope, m, p, left, right, different, period, j, -1.0)
      end
      # Local exits cancel. A shared acquisition may have different
      # incoming pressure even though the person makes the same jump.
      if !isempty(different) && sourced[_transition_index(m.graph,e.transition)]
        if record === nothing
          before = _edited_jump!(m, p, left, e, period)
          after = _edited_jump!(m, p, right, e, period)
          isfinite(after) || return -Inf
          delta = _add_rate(delta, after - before)
        else
          left[j] = transition(m.graph, e.transition).to
          record.new[b] = _edited_rate!(m, p, right, e, period)
        end
      else
        record === nothing || (record.new[b] = record.old[a])
        left[j] = right[j] = transition(m.graph, e.transition).to
      end
      if track
        slope = _incident_difference(slope, m, p, left, right, different, period, j, 1.0)
        refresh = _cancellation(abs(previous), abs(_value(slope)))
        updates += 1
      end
      a += 1
      b += 1
    else
      if t_old == time
        event = old[a]
        push!(edited, event.individual)
        if record === nothing
          delta = _add_rate(delta, -_edited_jump!(m, p, left, event, period))
        else
          left[event.individual] = transition(m.graph, event.transition).to
        end
        _mark_difference!(different, left, right, event.individual)
        a += 1
      end
      if t_new == time
        event = new[b]
        push!(edited, event.individual)
        if record === nothing
          jump = _edited_jump!(m, p, right, event, period)
          isfinite(jump) || return -Inf
          delta = _add_rate(delta, jump)
        else
          record.new[b] = _edited_rate!(m, p, right, event, period)
        end
        _mark_difference!(different, left, right, event.individual)
        b += 1
      end
    end
    if isempty(different)
      a > last_old && b > last_new && break
    elseif refresh && time < stop
      slope = _exit_difference(m, p, left, right, different, period, table)
      updates = 0
    end
  end
  if record !== nothing && b <= length(new)
    copyto!(record.new, b, record.old, a, length(new)-b+1)
  end
  return _value(delta)
end

# Visit accuracy and attendance depend only on the visit and its state.
# A reporting callback or joint law can read the whole history, so only
# constant detection and a fixed delay distribution use the local shortcut.
struct _ObservationIndex{L,D}
  law::L
  data::D
  rows::Dict{Int,Vector{Int}}
end

function _observation_index(law, data)
  components = Tuple(_observations(law, data))
  for (model, _) in components
    model isa VisitSchedule && continue
    model isa DelayedReports && model.detection isa Real &&
      model.delay isa UnivariateDistribution && continue
    return nothing
  end
  return map(components) do pair
    model, records = pair
    rows = Dict{Int,Vector{Int}}()
    if model isa VisitSchedule
      for (k, (i, _)) in enumerate(model.visits)
        push!(get!(Vector{Int}, rows, i), k)
      end
    else
      for (k, r) in enumerate(records)
        r isa Report && push!(get!(Vector{Int}, rows, r.individual), k)
      end
    end
    _ObservationIndex(model, records, rows)
  end
end

function _personal_reports(h, component, i, p, initial)
  law = component.law
  haskey(law.coverage, i) || return 0.0
  rows = get(component.rows, i, ())
  reports = (component.data[k] for k in rows)
  onsets = _report_onsets(h, law, i)
  return _report_score(h, law, onsets, reports, p, initial)
end

# Subtract each independent observation term before adding differences.
# Conditional path and time proposals already include scheduled visits.
# Omitting those terms directly also avoids subtracting them twice when
# a different channel has a much larger log likelihood.
function _observation_difference(problem, h, p, proposed, q; skip_visits=false)
  delta = _RateSum()
  for (law, data) in _observations(problem.law, problem.data)
    skip_visits && law isa VisitSchedule && continue
    next = observation_loglikelihood(proposed, law, data, q)
    isfinite(next) || return -Inf
    previous = observation_loglikelihood(h, law, data, p)
    # Very long delays for other people can round away the entire
    # contribution of the path being updated within one reporting law.
    if law isa DelayedReports && _wide_replay(previous)
      previous = _report_loglikelihood(h, law, data, p, zero(BigFloat))
      next = _report_loglikelihood(proposed, law, data, q, zero(BigFloat))
    end
    delta = _add_rate(delta, Float64(next - previous))
  end
  return _value(delta)
end

function _observation_change(problem, draw, h, p, score)
  old = draw.score.observation
  if problem.law isa Union{IndependentObservations,DelayedReports} && _wide_replay(old)
    return _observation_difference(problem, draw.history, draw.parameters, h, p)
  end
  return score - old
end

function _observation_edit(problem, draw, proposed, edited)
  p, h = draw.parameters, draw.history
  if problem.observation_index === nothing
    score = observation_loglikelihood(proposed, problem.law, problem.data, p)
    return score, _observation_change(problem, draw, proposed, p, score)
  end
  difference = _RateSum()
  for component in problem.observation_index, i in edited
    law = component.law
    if law isa VisitSchedule
      for k in get(component.rows, i, ())
        t = law.visits[k][2]
        old, new = state_at(h, i, t), state_at(proposed, i, t)
        old === new && continue
        increase = _visit_logprob(law, component.data, k, new, p) -
                   _visit_logprob(law, component.data, k, old, p)
        isfinite(increase) || return -Inf, -Inf
        difference = _add_rate(difference, increase)
      end
    else
      initial = _wide_replay(draw.score.observation) ? zero(BigFloat) : 0.0
      increase = Float64(_personal_reports(proposed, component, i, p, initial) -
                         _personal_reports(h, component, i, p, initial))
      isfinite(increase) || return -Inf, -Inf
      difference = _add_rate(difference, increase)
    end
  end
  delta = _value(difference)
  return draw.score.observation + delta, delta
end

# Keep the differences for acceptance even when adding a change to a
# very large log density rounds back to its old value. Assignments and
# sequence trees are reconstructed separately for the proposed path.
function _edit_score!(work, problem, draw, h)
  m, p = problem.model, draw.parameters
  # A very large common survival cost can obscure a change even in
  # a compensated sum. Full replay can difference these paths exactly.
  if _same_scoring_window(m, draw.history, h) && h.ties === :reject && draw.history.ties === :reject &&
     !_wide_replay(draw.score.epidemic)
    table = _configure!(work.updates, m)
    if table !== nothing
      edited = BitSet()
      delta = _edit_delta(m, p, draw.history, h, table, edited)
      delta == -Inf && return nothing
      old = draw.score.epidemic
      result = old + delta
      # Rebuild if catastrophic cancellation could conceal a residual.
      if isfinite(result) && !_cancellation(abs(old), abs(result))
        table.edits += 1
        observed, difference = _observation_edit(problem, draw, h, edited)
        score = HistoryScore(result, 0, observed, draw.score.prior, 0)
        return (score=score, epidemic=delta, observation=difference)
      end
    end
  end
  score = _score!(work, m, h, p, problem.law, problem.data, problem.priors; incremental=true)
  delta = _epidemic_difference(work, m, draw.history, p, draw.score.epidemic, h, p, score.epidemic)
  return (score=score, epidemic=delta,
          observation=_observation_change(problem, draw, h, p, score.observation))
end
