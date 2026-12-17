# Compare the proposed path with the accepted one over their union of
# event times. Keep just two state vectors and the people in different
# states. There are no accepted rate buffers to undo on rejection.
function _rate_difference(delta, m, p, left, right, different, period, k, r, reverse, gap)
  from = m.graph.transitions[k].from
  for i in different
    # Include *all* sources for a changed recipient, even when a proposed
    # date makes a formerly ineligible pair contribute for the first time.
    old = left[i] === from ? _hazard(r, m, p, i, left, period, nothing, nothing) : 0.0
    new = right[i] === from ? _hazard(r, m, p, i, right, period, nothing, nothing) : 0.0
    delta = _exposure_difference(delta, old, new, gap)
  end
  r isa SourceRates || return delta
  for j in different
    before, after = left[j] in m.graph.infectious, right[j] in m.graph.infectious
    before || after || continue
    before && after && r.pair isa AbstractMatrix && continue
    # The other recipients include never-infected bystanders. Skip
    # changed recipients because their full exits have already entered.
    for i in _recipients(reverse, left, j)
      i in different && continue
      left[i] === from || continue
      old = before ? _pair_rate(r.pair, p, m.population, i, j, left, period) : 0.0
      new = after ? _pair_rate(r.pair, p, m.population, i, j, right, period) : 0.0
      delta = _exposure_difference(delta, old, new, gap)
    end
  end
  return delta
end

function _waiting_difference(delta, m, p, left, right, different, period, table, gap)
  (isempty(different) || iszero(gap)) && return delta
  for (k, r) in enumerate(values(m.rates))
    delta = _rate_difference(delta, m, p, left, right, different, period,
                             k, r, table.reverse[k], gap)
  end
  return delta
end

function _edited_jump!(m, p, states, event, period)
  i = event.individual
  edge = transition(m.graph, event.transition)
  states[i] === edge.from || return -Inf
  r = getproperty(m.rates, event.transition)
  rate = _hazard(r, m, p, i, states, period, nothing, nothing)
  states[i] = edge.to
  return log(rate)
end

function _mark_difference!(different, left, right, i)
  if left[i] === right[i]
    delete!(different, i)
  else
    push!(different, i)
  end
end

function _edit_delta(m, p, current, proposed, table, edited)
  old, new = current.events, proposed.events
  a = 1
  while a <= min(length(old), length(new)) && old[a] === new[a]
    a += 1
  end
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
  while time < m.window[2]
    t_old = a > length(old) ? Inf : old[a].time
    t_new = b > length(new) ? Inf : new[b].time
    change = _next_change(m, period)
    boundary = min(t_old, t_new, change, m.window[2])
    delta = _waiting_difference(delta, m, p, left, right, different, period, table, boundary-time)
    time = boundary
    change == time && (period += 1)
    # A fixed jump inside a changed interval may have a different hazard.
    same = t_old == time && t_new == time && old[a] === new[b]
    if same && isempty(different)
      e = old[a]
      left[e.individual] = right[e.individual] = transition(m.graph, e.transition).to
      a += 1
      b += 1
    else
      if t_old == time
        event = old[a]
        same || push!(edited, event.individual)
        delta = _add_rate(delta, -_edited_jump!(m, p, left, event, period))
        _mark_difference!(different, left, right, event.individual)
        a += 1
      end
      if t_new == time
        event = new[b]
        same || push!(edited, event.individual)
        jump = _edited_jump!(m, p, right, event, period)
        isfinite(jump) || return -Inf
        delta = _add_rate(delta, jump)
        _mark_difference!(different, left, right, event.individual)
        b += 1
      end
    end
    a > last_old && b > last_new && isempty(different) && break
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

function _personal_reports(h, component, i, p)
  law = component.law
  haskey(law.coverage, i) || return 0.0
  rows = get(component.rows, i, ())
  reports = (component.data[k] for k in rows)
  onsets = _report_onsets(h, law, i)
  return _report_score(h, law, onsets, reports, p)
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
    delta = _add_rate(delta, next - previous)
  end
  return _value(delta)
end

function _observation_change(problem, draw, h, p, score)
  old = draw.score.observation
  if problem.law isa IndependentObservations && _wide_replay(old)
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
      increase = _personal_reports(proposed, component, i, p) - _personal_reports(h, component, i, p)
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
  if m.conditioning === :fixed && h.ties === :reject && draw.history.ties === :reject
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
