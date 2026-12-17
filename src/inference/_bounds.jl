_onset_bounds(id, extents, obs) = (obs.infection[id] - extents.infection[2],
                                  obs.infection[id] - extents.infection[1])

function _infection_report_bounds(id, extents, obs, events::Events{T}) where T
  lower, upper = _onset_bounds(id, extents, obs)
  # An initial exposure has no known start time for the latent-period bound.
  if State_E ∈ T && events.exposure[id] != -Inf
    lower = max(lower, events.exposure[id] + extents.exposure[1])
    upper = min(upper, events.exposure[id] + extents.exposure[2])
  end
  return lower, upper
end

function _instantaneous_onset_bounds(id, extents, obs, events, network)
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
  for child in _pathway_from(id, network; depth=1, include_id=false)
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

function _bounds(
  id::Int64,
  new_state::DiseaseState,
  extents::EventExtents{T},
  obs::EventObservations{T, M},
  events::Events{T},
  network::TransmissionNetwork) where {
    T <: DiseaseStateSequence,
    M <: AbstractILM}

  if new_state == State_E
    lowerbounds = [events.infection[id] - extents.exposure[2]]
    upperbounds = [events.infection[id] - extents.exposure[1]]
    path_to = _pathway_to(id, network, depth = 1)
    if path_to != nothing
      if path_to[2] != nothing
        parent_host = path_to[2]
        push!(lowerbounds, events.infection[parent_host])
        if (T == SEIR) && !isnan(events.removal[parent_host])
          push!(upperbounds, events.removal[parent_host])
        end
      end
    else
      error("Event inconsistent with TransmissionNetwork")
    end
  elseif new_state == State_I
    path_from = _pathway_from(id, network, depth = 1)
    lower, upper = _infection_report_bounds(id, extents, obs, events)
    lowerbounds, upperbounds = [lower], [upper]
    if State_E ∈ T
      if length(path_from) > 1
        child_hosts = path_from[2:end]
        append!(upperbounds, events.exposure[child_hosts])
      end
    else
      path_to = _pathway_to(id, network, depth = 1)
      if length(path_from) > 1
        child_hosts = path_from[2:end]
        append!(upperbounds, events.infection[child_hosts])
      end
      if path_to != nothing
        if path_to[2] != nothing
          parent_host = path_to[2]
          push!(lowerbounds, events.infection[parent_host])
          if (T == SIR) && !isnan(events.removal[parent_host])
            push!(upperbounds, events.removal[parent_host])
          end
        end
      else
        error("Event inconsistent with TransmissionNetwork")
      end
    end
  elseif new_state == State_R
    path_from = _pathway_from(id, network, depth = 1)
    lower, upper = _removal_report_bounds(id, extents, obs)
    lowerbounds, upperbounds = [lower], [upper]
    if length(path_from) > 1
      child_hosts = path_from[2:end]
      if T == SEIR
        append!(lowerbounds, events.exposure[child_hosts])
      elseif T == SIR
        append!(lowerbounds, events.infection[child_hosts])
      end
    end
  end
  @debug "Transition of $id into $new_state with bounds: \n  [max($(round.(lowerbounds, digits=3))),\n   min($(round.(upperbounds, digits=3)))]"
  lowerbound = maximum(lowerbounds)
  upperbound = minimum(upperbounds)
  if lowerbound > upperbound
    @warn "Lower > upper bound for transition of i=$id into $new_state" lower = lowerbounds upper = upperbounds
  end
  return lowerbound, upperbound
end


function _bounds(
  last_event::Event,
  extents::EventExtents{T},
  obs::EventObservations{T, M},
  events::Events{T},
  network::TransmissionNetwork) where {
    T <: DiseaseStateSequence,
    M <: AbstractILM}

  return _bounds(last_event.individual,
                 _course_edge(T, last_event).to,
                 extents, obs, events, network)
end


function _bounds(
  id::Int64,
  new_state::DiseaseState,
  extents::EventExtents{T},
  obs::EventObservations{T, M},
  events::Events{T}) where {
    T <: DiseaseStateSequence,
    M<: AbstractILM}

  lowerbound, upperbound = if new_state == State_E
    (events.infection[id] - extents.exposure[2], events.infection[id] - extents.exposure[1])
  elseif new_state == State_I
    _infection_report_bounds(id, extents, obs, events)
  elseif new_state == State_R
    _removal_report_bounds(id, extents, obs)
  end
  @debug "Transition of $id into $new_state with bounds: [$lowerbound, $upperbound]"
  if lowerbound > upperbound
    @warn "Lower > upper bound for transition of i=$id into $new_state" lower = lowerbound upper = upperbound
  end
  return lowerbound, upperbound
end


function _bounds(
  last_event::Event,
  extents::EventExtents{T},
  obs::EventObservations{T, M},
  events::Events{T}) where {
    T <: DiseaseStateSequence,
    M <: AbstractILM}

  return _bounds(last_event.individual,
                 _course_edge(T, last_event).to,
                 extents, obs, events)
end
