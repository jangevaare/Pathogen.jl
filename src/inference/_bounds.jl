_onset_bounds(id, extents, obs) = (obs.infection[id] - extents.infection[2],
                                  obs.infection[id] - extents.infection[1])

_exposure_bounds(onset, extents) = (onset - extents.exposure[2], onset - extents.exposure[1])

function _infection_report_bounds(id, extents, obs, events::Events{T}) where T
  lower, upper = _onset_bounds(id, extents, obs)
  # An initial exposure has no known start time for the latent-period bound.
  if State_E ∈ T && events.exposure[id] != -Inf
    # Test endpoints in the same direction as the latency draw. Adding
    # the delay back to a rounded exposure can exclude a pinned onset.
    exposure = events.exposure[id]
    exposure > last(_exposure_bounds(lower,extents)) &&
      (lower = max(lower, exposure + extents.exposure[1]))
    exposure < first(_exposure_bounds(upper,extents)) &&
      (upper = min(upper, exposure + extents.exposure[2]))
  end
  return lower, upper
end

function _instantaneous_onset_bounds(id, extents, obs, events, network, children=nothing)
  lower, upper = _onset_bounds(id, extents, obs)
  removals = events.removal
  if removals !== nothing && !isnan(removals[id])
    upper = min(upper, removals[id])
  end
  network === nothing && return lower, upper

  parent = _source(id, network)
  network.external[id] || parent !== nothing || error("Event inconsistent with TransmissionNetwork")
  if parent !== nothing
    # At equal dates exposure precedes both onset and removal.
    lower = max(lower, nextfloat(events.infection[parent]))
    if removals !== nothing && !isnan(removals[parent])
      upper = min(upper, removals[parent])
    end
  end
  for child in _date_children(children, network, id)
    upper = min(upper, prevfloat(events.exposure[child]))
  end
  return lower, upper
end

function _removal_report_bounds(id, extents, obs)
  lower = obs.removal[id] - extents.removal[2]
  # A known initial infection can have a removal report and no onset report.
  onset = obs.infection[id]
  isnan(onset) || (lower = max(lower, onset))
  return lower, obs.removal[id] - extents.removal[1]
end

# While the network stays fixed, the same children constrain every
# date batch. A coupled proposal must instead consult the current links
# in each direction, including any proposed parent changes.
_date_children(index, network, id) = index[id]
_date_children(::Nothing, network, id) =
  (j for j in 1:individuals(network) if _source(j, network) === id)

function _bounds(id::Int, state::DiseaseState, extents::EventExtents{T},
                 obs::EventObservations{T}, events::Events{T},
                 network::Union{Nothing,TransmissionNetwork}=nothing, children=nothing) where T
  lower, upper = if state == State_E
    _exposure_bounds(events.infection[id],extents)
  elseif state == State_I
    _infection_report_bounds(id, extents, obs, events)
  elseif state == State_R
    _removal_report_bounds(id, extents, obs)
  else
    throw(ArgumentError("Unrecognized event destination $state"))
  end

  if network !== nothing
    acquisition = first(_course(T)).to
    if state == acquisition
      parent = _source(id, network)
      network.external[id] || parent !== nothing || error("Event inconsistent with TransmissionNetwork")
      if parent !== nothing
        lower = max(lower, events.infection[parent])
        if events.removal !== nothing && !isnan(events.removal[parent])
          upper = min(upper, events.removal[parent])
        end
      end
    end
    if state == State_I || state == State_R
      dates = events[acquisition]
      for child in _date_children(children, network, id)
        if state == State_I
          upper = min(upper, dates[child])
        else
          lower = max(lower, dates[child])
        end
      end
    end
  end
  @debug "Transition of $id into $state with bounds [$lower, $upper]"
  if lower > upper
    @warn "Lower > upper bound for transition of i=$id into $state" lower upper
  end
  return lower, upper
end

function _bounds(event::Event, extents::EventExtents{T}, obs::EventObservations{T},
                 events::Events{T}, network=nothing, children=nothing) where T
  return _bounds(event.individual, _course_edge(T, event).to, extents, obs, events, network, children)
end
