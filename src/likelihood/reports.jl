# The compact courses keep their historical conditioning on the first
# finite event and fixed set of observed cases. A hard delay bound contributes
# zero within its support. It is not a fitted report-delay density.
_course_observation_score(fit, events) =
  _report_score(fit.model.initial, fit.model.observations, fit.evidence.data, events)

function _report_score(initial, ee, obs, events::Events{S}) where S
  for i in eachindex(obs.infection)
    pending = false
    for edge in _course(S)
      pending = pending || edge.from == initial[i]
      state = edge.to
      t = events[state][i]
      report = state == State_E ? obs.infection[i] : obs[state][i]
      if !pending
        t == -Inf || return -Inf
        (state == State_E || report == -Inf || isnan(report)) || return -Inf
      elseif isnan(report)
        isnan(t) || return -Inf
      else
        state == State_R && isnan(events.infection[i]) && return -Inf
        isfinite(t) && isfinite(report) || return -Inf
        # Check each duration once. The exposure row already tests
        # latency with the subtraction used to generate that date.
        lo, hi = state === State_I ? _onset_bounds(i,ee,obs) : _bounds(i,state,ee,obs,events)
        lo <= t <= hi || return -Inf
      end
    end
  end
  return 0.0
end

function observation_loglikelihood(h::History, ee::EventExtents{S}, reports::EventObservations{S}, p) where S
  return _report_score(h.initial, ee, reports, Events{S}(h))
end

function _date_support(ee::EventExtents{S}, reports, h, e, limits) where S
  edge = transition(h.graph, e.transition)
  lo, hi = _bounds(e.individual, edge.to, ee, reports, Events{S}(h))
  return max(lo, first(limits)), min(hi, last(limits))
end

# Additional date and network moves use the general graph target. The
# envelope is a function of the reports and their hard delay bounds,
# independent of the current first and last event dates.
function _report_windows(fit, events::Events{S}) where S
  obs, ee = fit.event_observations, fit.event_extents
  windows = EventWindow[]
  for edge in _course(S), i in eachindex(obs.infection)
    isfinite(events[edge.to][i]) || continue
    lower, upper = if edge.to === State_E
      lo, hi = _onset_bounds(i, ee, obs)
      lo - ee.exposure[2], hi - ee.exposure[1]
    elseif edge.to === State_I
      _onset_bounds(i, ee, obs)
    else
      _removal_report_bounds(i, ee, obs)
    end
    push!(windows, EventWindow(i, edge.name, lower, upper))
  end
  span = isempty(windows) ? (0.0, 1.0) :
         (prevfloat(minimum(w -> w.lower, windows)), maximum(w -> w.upper, windows))
  return span, windows
end
