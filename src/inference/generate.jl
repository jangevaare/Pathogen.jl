function generate(rng::AbstractRNG, ::Type{Transmission}, tr::TransmissionRates,
                  prior::Union{Nothing, TNDistribution}, id::Int64)
  if prior !== nothing
    logs = _course_origins(tr, prior, id)
    isempty(logs) && return nothing
    j = first(_draw_origin(rng, logs))
    return j == 0 ? ExogenousTransmission(id) : EndogenousTransmission(id, j)
  end
  # Preserve the two-stage draw used by the notebook simulations.
  internal = view(tr.internal, :, id)
  outside, inside = tr.external[id], sum(internal)
  total = outside + inside
  iszero(total) && return nothing
  # Use half-open intervals. An exact zero cannot select an impossible
  # introduction or a leading inactive source.
  u = rand(rng) * total
  (u < outside || iszero(inside)) && return ExogenousTransmission(id)
  u = rand(rng) * inside
  mass = 0.
  last_source = 0
  for j in eachindex(internal)
    iszero(internal[j]) && continue
    last_source = j
    mass += internal[j]
    u < mass && break
  end
  return EndogenousTransmission(id, last_source)
end

function generate(
  rng::AbstractRNG,
  ::Type{TransmissionNetwork},
  starting_states::DiseaseStates,
  tr::TransmissionRates,
  tnd::Union{Nothing, TNDistribution},
  ids::Vector{Int64})
  tn = TransmissionNetwork(starting_states)
  for i in ids
    tx = generate(rng, Transmission, tr, tnd, i)
    update!(tn, tx)
  end
  dropzeros!(tn.internal)
  return tn
end

function generate(
  rng::AbstractRNG,
  ::Type{TransmissionNetwork},
  tr::TransmissionRates,
  mcmc::MCMC,
  ids::Vector{Int64})
  return generate(rng, TransmissionNetwork, mcmc.starting_states, tr, mcmc.transmission_network_prior, ids)
end

function generate(
  rng::AbstractRNG,
  ::Type{TransmissionNetwork},
  lasttn::TransmissionNetwork,
  tr::TransmissionRates,
  tnd::Union{Nothing, TNDistribution},
  ids)
  tn = copy(lasttn)
  for i in ids
    tn.external[i] = 0
    for k in nzrange(tn.internal, i)
      nonzeros(tn.internal)[k] = false
    end
    tx = generate(rng, Transmission, tr, tnd, i)
    update!(tn, tx)
  end
  dropzeros!(tn.internal)
  return tn
end

function generate(
  rng::AbstractRNG,
  ::Type{TransmissionNetwork},
  lasttn::TransmissionNetwork,
  tr::TransmissionRates,
  mcmc::MCMC,
  ids)
  return generate(rng, TransmissionNetwork, lasttn, tr, mcmc.transmission_network_prior, ids)
end

function generate(
  rng::AbstractRNG,
  ::Type{Events},
  obs::EventObservations{T},
  extents::EventExtents{T}) where T <: DiseaseStateSequence
  states = fill(State_S, individuals(obs))
  for i in eachindex(states)
    if obs.infection[i] == -Inf
      states[i] = State_R ∈ T && obs.removal[i] == -Inf ? State_R : State_I
    end
  end
  return generate(rng, Events, obs, extents, states)
end

function generate(
  rng::AbstractRNG,
  ::Type{Events},
  obs::EventObservations{T},
  extents::EventExtents{T},
  starting_states::DiseaseStates) where T <: DiseaseStateSequence
  length(starting_states) == individuals(obs) ||
    throw(DimensionMismatch("Observations and starting states must have equal lengths"))
  events = Events{T}(starting_states)
  for i in eachindex(starting_states)
    report = obs.infection[i]
    if events.infection[i] == -Inf
      (report == -Inf || isnan(report)) ||
        throw(ArgumentError("Infection report conflicts with starting state for individual $i"))
    elseif !isnan(report)
      isfinite(report) ||
        throw(ArgumentError("Expected a finite infection report for individual $i"))
      i_lb, i_ub = _onset_bounds(i,extents,obs)
      i_time = i_lb == i_ub ? i_lb : rand(rng, Uniform(i_lb, i_ub))
      events.infection[i] = i_time
      if State_E ∈ T && events.exposure[i] != -Inf
        e_lb, e_ub = _exposure_bounds(i_time,extents)
        events.exposure[i] = e_lb == e_ub ? e_lb : rand(rng, Uniform(e_lb, e_ub))
      end
    end
    if State_R ∈ T && !isnan(obs.removal[i])
      isnan(events.infection[i]) &&
        throw(ArgumentError("A removal report needs a known initial infection or an onset report for individual $i"))
      report = obs.removal[i]
      if events.removal[i] == -Inf
        report == -Inf ||
          throw(ArgumentError("Removal report conflicts with starting state for individual $i"))
      else
        isfinite(report) ||
          throw(ArgumentError("Expected a finite removal report for individual $i"))
        r_lb, r_ub = _removal_report_bounds(i, extents, obs)
        events.removal[i] = r_lb == r_ub ? r_lb : rand(rng, Uniform(r_lb, r_ub))
      end
    end
  end
  return events
end

function generate(rng::AbstractRNG, ::Type{Events}, mcmc::MCMC)
  return generate(rng, Events, mcmc.event_observations, mcmc.event_extents, mcmc.starting_states)
end

function _event_distribution(event, σ, extents, obs, events, network=nothing)
  return _event_distribution(event, σ, _bounds(event, extents, obs, events, network))
end

function _event_distribution(event, σ, bounds)
  lower, upper = bounds
  # An exactly observed date has a point mass. A continuous truncated
  # normal over an interval of width zero would have no normalizer.
  lower == upper == event.time && return nothing
  return truncated(Normal(event.time, σ), lower, upper)
end

function generate(rng::AbstractRNG, ::Type{Event}, last_event::Event,
                  σ::Float64, extents::EventExtents{T}, obs::EventObservations,
                  events::Events{T}) where T <: DiseaseStateSequence
  proposal = _event_distribution(last_event, σ, extents, obs, events)
  return proposal === nothing ? last_event : Event(rand(rng, proposal), last_event)
end

function generate(rng::AbstractRNG, ::Type{Event}, last_event::Event,
                  σ::Float64, extents::EventExtents{T}, obs::EventObservations,
                  events::Events{T}, network::TransmissionNetwork) where T <: DiseaseStateSequence
  proposal = _event_distribution(last_event, σ, extents, obs, events, network)
  return proposal === nothing ? last_event : Event(rand(rng, proposal), last_event)
end

# With zero latency, exposure and onset are one time coordinate. When
# both columns are in a batch, apply the move at their first position.
function _batch_indices(indices, extents, events)
  extents.exposure == (0.0, 0.0) || return indices
  n = individuals(events)
  return unique(index -> index <= n ? index + n : index, indices)
end

# Remove duplicate coordinates before shuffling. In column order an
# exposure precedes its matching onset, so a coupled move still sees
# the acquisition and can propose a parent for it. An entry exposure
# has no finite date and leaves the onset in the list.
function _date_order(rng,events,extents)
  indices = findall(isfinite,convert(Vector{Float64},events))
  dates = _batch_indices(indices,extents,events)
  return sample(rng,dates,length(dates),replace=false)
end

_linked_latency(id, state, extents, events) =
  extents.exposure == (0.0, 0.0) && state in (State_E, State_I) && isfinite(events.exposure[id])

_batch_bounds(event, linked, extents, obs, events, network, children) =
  linked ? _instantaneous_onset_bounds(event.individual, extents, obs, events, network, children) :
           _bounds(event, extents, obs, events, network, children)

function _set_batch_time!(events, event, time, linked)
  if linked
    events.exposure[event.individual] = events.infection[event.individual] = _time_key(time)
  else
    update!(events, Event(time, event))
  end
end

# A batch is a sequence of conditional proposals. Its reverse density uses the
# same index order, starting at the proposed history and restoring the old times.
function _propose_events(rng::AbstractRNG, current::Events{T}, indices,
                         σ::Float64, extents, obs, network=nothing, children=nothing) where T
  proposed = copy(current)
  σ == 0.0 && return proposed, 0.0
  states = _destinations(T)
  n = individuals(current)
  log_forward = 0.0
  for index in _batch_indices(indices, extents, current)
    id, state = mod1(index, n), states[fld(index-1, n)+1]
    event = _course_event(T, proposed[state][id], id, state, n)
    linked = _linked_latency(id, state, extents, proposed)
    bounds = _batch_bounds(event, linked, extents, obs, proposed, network, children)
    bounds[1] <= bounds[2] || return proposed, -Inf
    linked && !(bounds[1] <= event.time <= bounds[2]) && return proposed, -Inf
    distribution = _event_distribution(event, σ, bounds)
    distribution === nothing && continue
    time = rand(rng, distribution)
    log_forward += logpdf(distribution, time)
    _set_batch_time!(proposed, event, time, linked)
  end
  return proposed, log_forward
end

function _event_logproposal(target::Events{T}, source::Events{T}, indices,
                            σ::Float64, extents, obs, network=nothing, children=nothing) where T
  intermediate = copy(source)
  states = _destinations(T)
  n = individuals(source)
  log_density = 0.0
  for index in _batch_indices(indices, extents, source)
    id, state = mod1(index, n), states[fld(index-1, n)+1]
    event = _course_event(T, intermediate[state][id], id, state, n)
    time = target[state][id]
    linked = _linked_latency(id, state, extents, intermediate)
    linked && target.exposure[id] != target.infection[id] && return -Inf
    if σ == 0.0
      time == event.time || return -Inf
      continue
    end
    lower, upper = _batch_bounds(event, linked, extents, obs, intermediate, network, children)
    linked && !(lower <= event.time <= upper) && return -Inf
    lower == upper == time == event.time && continue
    lower < upper && lower <= time <= upper || return -Inf
    log_density += logpdf(truncated(Normal(event.time, σ), lower, upper), time)
    _set_batch_time!(intermediate, event, time, linked)
  end
  return log_density
end

function generate(rng::AbstractRNG, ::Type{RiskParameters{T}},
                  priors::RiskPriors{T}) where T<:DiseaseStateSequence
  groups = map(_risk_groups(priors)) do group
    group === nothing ? nothing : Float64[rand(rng, prior) for prior in group]
  end
  return RiskParameters{T}(groups...)
end

function generate(rng::AbstractRNG, ::Type{RiskParameters}, mcmc::MCMC{T}) where T <: DiseaseStateSequence
  return generate(rng, RiskParameters{T}, mcmc.risk_priors)
end

_free_covariance_indices(Σ) = [i for i in axes(Σ,1) if !iszero(Σ[i,i])]

function _gaussian_proposal(rng, center, Σ)
  n = length(center)
  size(Σ) == (n,n) || throw(DimensionMismatch("Proposal covariance and parameter counts must match"))
  n == 0 && return center
  all(i -> !iszero(Σ[i,i]),1:n) && return rand(rng,MvNormal(center,Σ))
  for i in 1:n
    if iszero(Σ[i,i]) && !(all(iszero,view(Σ,i,:)) && all(iszero,view(Σ,:,i)))
      throw(ArgumentError("A fixed parameter needs a zero covariance row and column"))
    end
  end
  free = _free_covariance_indices(Σ)
  isempty(free) && return center
  proposal = copy(center)
  proposal[free] = rand(rng,MvNormal(center[free],Σ[free,free]))
  return proposal
end

function generate(
  rng::AbstractRNG,
  ::Type{RiskParameters{T}},
  last_rparams::RiskParameters{T},
  Σ::Array{Float64, 2}) where {
  T <: DiseaseStateSequence}
  length(last_rparams) == 0 && size(Σ) == (0,0) && return last_rparams
  center = convert(Vector{Float64},last_rparams)
  values = _gaussian_proposal(rng,center,Σ)
  return values === center ? last_rparams : _like(last_rparams,values)
end

function generate(
  rng::AbstractRNG,
  ::Type{RiskParameters{T}},
  mc::MarkovChain{T},
  Σ::Array{Float64, 2}) where {
  T <: DiseaseStateSequence}
  return generate(rng, RiskParameters{T}, mc.current.parameters.risk, Σ)
end

_frequency_family(family) = _builtin_family(family) && !(family <: Union{JC69,K80})

function _substitution_rate_count(family, total::Integer)
  _frequency_family(family) || return total
  total >= 4 || throw(ArgumentError("Give four stationary-frequency values after the rate parameters"))
  return total - 4
end

function _check_frequency_priors(family, priors)
  _frequency_family(family) || return nothing
  nrates = _substitution_rate_count(family,length(priors))
  for d in view(priors,nrates+1:length(priors))
    minimum(d) == maximum(d) && continue
    throw(ArgumentError("The four frequencies must sum to one. Supply fixed values as " *
                        "point masses or use a graph substitution callback with three free coordinates."))
  end
  return nothing
end

# The built-in stationary-frequency models accept separate arrays or
# scalar arguments. Keep the public flat parameter/prior order.
_build_substitution(family, values; safe=true) = _frequency_family(family) ?
  family(values...;safe=safe) : family(values;safe=safe)

function generate(rng::AbstractRNG, ::Type{SM},
                  priors::Vector{UnivariateDistribution}) where SM<:NucleicAcidSubstitutionModel
  _builtin_family(SM) || return SM([rand(rng, prior) for prior in priors])
  _check_frequency_priors(SM,priors)
  return _build_substitution(SM,Float64[rand(rng, prior) for prior in priors])
end

# Prior mass outside a substitution model's support gives an unsuccessful
# attempt. Do not redraw here or silently renormalize the prior.
function _prior_substitution(rng, fit)
  family, priors = fit.substitution_model, fit.substitution_model_prior
  _builtin_family(family) || return generate(rng, family, priors)
  _check_frequency_priors(family,priors)
  values = Float64[rand(rng, prior) for prior in priors]
  _supported_substitution(family, values) || return nothing
  return _build_substitution(family,values)
end

function generate(rng::AbstractRNG, ::Type{SM}, last_sm::SM,
                  Σ::Array{Float64,2}) where SM<:NucleicAcidSubstitutionModel
  size(Σ) == (0,0) && return last_sm
  # Read the concrete fields even when the caller specifies the abstract
  # family. For a rate-only proposal the base frequencies are held fixed.
  center = [getproperty(last_sm, name) for name in fieldnames(typeof(last_sm))]
  if _frequency_family(SM)
    nrates = _substitution_rate_count(SM,length(center))
    size(Σ) == (nrates,nrates) ||
      throw(ArgumentError("Use a covariance for the substitution rates only. " *
                          "The four stationary frequencies must stay on the simplex."))
    rates = center[1:nrates]
    proposal = _gaussian_proposal(rng,rates,Σ)
    proposal === rates && return last_sm
    return _build_substitution(SM,[proposal; center[nrates+1:end]];safe=false)
  end
  proposal = _gaussian_proposal(rng,center,Σ)
  return proposal === center ? last_sm : SM(proposal;safe=false)
end

# Calls without an RNG retain the default-stream API.
generate(::Type{T}, args...; kwargs...) where {T <: Union{Transmission, TransmissionNetwork, Events, Event, RiskParameters, NucleicAcidSubstitutionModel}} =
  generate(_default_rng(), T, args...; kwargs...)
