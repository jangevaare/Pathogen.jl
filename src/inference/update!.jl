# Partition without dropping the remainder when the event count is not divisible.
_event_batch(n::Integer, batches::Integer, batch::Integer) =
  (fld(n * (batch-1), batches)+1):fld(n * batch, batches)

_default_network(::AbstractEventUpdate) = ConditionalNetworkDraw()
_conditioned(draw::ConditionalNetworkDraw) = draw.condition_on_network
_conditioned(::ParentMove) = true
_coupled(draw::ParentMove) = draw.coupled
_coupled(::ConditionalNetworkDraw) = false

function _resolve_sampler(m::MCMC{S,M}, sampler::EpidemicSampler) where {S,M}
  network = sampler.transmission_network
  if M <: TNILM
    network === nothing && (network = _default_network(sampler.event_times))
    network isa ConditionalNetworkDraw || throw(ArgumentError("TN-ILM requires ConditionalNetworkDraw"))
  else
    network === nothing && (network = ParentMove())
    network isa ParentMove || throw(ArgumentError("PhyloILM requires ParentMove"))
  end
  _check_events(sampler.event_times, m, network)
  return EpidemicSampler(sampler.risk_parameters, sampler.event_times, network,
                         sampler.substitution_parameters, sampler.joint_parameters && M <: PhyloILM)
end

function _check_events(move::BatchedEventMoves, m, network)
  if move.shift && network isa ParentMove
    throw(ArgumentError("A common time shift can change the sequence likelihood in PhyloILM"))
  end
end

function _legacy_sampler(m::MCMC{S,M}, σ; condition_on_network::Bool=false,
                         event_batches::Int=1, batch_size=nothing, shift::Bool=false,
                         split_parameters::Bool=false, DA_couple::Bool=false) where {S,M}
  moves = BatchedEventMoves(σ; batches=event_batches, batch_size=batch_size, shift=shift)
  network = M <: TNILM ? ConditionalNetworkDraw(condition_on_network) : ParentMove(DA_couple)
  return _resolve_sampler(m, EpidemicSampler(event_times=moves, transmission_network=network,
                                             joint_parameters=!split_parameters))
end

function _event_plan(rng, move::BatchedEventMoves, events, starting_states)
  indices = findall(isfinite, convert(Vector{Float64}, events))
  isempty(indices) && return indices
  return sample(rng, indices, length(indices); replace=false)
end

# The tree uses acquisition dates, fixed observation dates, the network and
# the first finite event. A later removal alone cannot affect sequence data.
function _same_tree_dates(a, b)
  isequal(_diagnostic_acquisition(a), _diagnostic_acquisition(b)) || return false
  return _tree_start_time(a, Float64[]) == _tree_start_time(b, Float64[])
end

function _event_proposal!(rng, s, w, move, network_update, indices, stats)
  m = w.model
  conditioned = _conditioned(network_update)
  fixed = conditioned ? s.network : nothing
  stats.events.proposals += 1
  push!(stats.events.sizes, length(indices))
  events, forward = _propose_events(rng, s.events, indices, move.σ,
                                    m.event_extents, m.event_observations, fixed)
  logu = log(rand(rng))
  isfinite(forward) || return false
  ll, rates, ids = _replay!(w, s.risk, events, stats.events)
  isfinite(ll) && _has_network_support(rates, m.transmission_network_prior, ids) || return false

  # Acquisition times occupy the first column in every disease sequence.
  # A coupled reverse time proposal is conditioned on the proposed parents.
  network = s.network
  redrawn = Int[]
  if _coupled(network_update)
    redrawn = [i for i in indices if i <= individuals(events)]
    if !isempty(redrawn)
      network = generate(rng, TransmissionNetwork, s.network, rates, m, redrawn)
      stats.network.draws += length(redrawn)
    end
  end
  reverse = _event_logproposal(s.events, events, indices, move.σ,
                               m.event_extents, m.event_observations, conditioned ? network : nothing)
  isfinite(reverse) || return false
  epi = ll + logprior(s.risk, m.risk_priors)
  logratio = epi - s.epidemic + reverse - forward
  terms = s.terms
  if conditioned
    terms = _parent_terms(m, network, rates, ids)
    isfinite(sum(terms)) || return false
    # Conditional source proposal factors cancel for exactly these recipients.
    logratio += _retained_network_logratio(terms, s.terms, redrawn)
  end
  seq = s.sequence
  if s.substitution !== nothing && !(network === s.network && _same_tree_dates(s.events, events))
    logu <= logratio - s.sequence || return true
    seq = _sequence_score(m, events, network, s.substitution, stats.events)
    isfinite(seq) || return false
    logratio += seq - s.sequence
  end
  if isfinite(logratio) && logu <= logratio
    stats.events.accepted += 1
    stats.events.changes += first(_diagnostic_event_changes(s.events, events)) > 0
    if !isempty(redrawn)
      stats.network.changes += count(i -> _diagnostic_parent(s.network, i) !=
                                           _diagnostic_parent(network, i), redrawn)
    end
    s.events, s.epidemic, s.sequence, s.network, s.terms = events, epi, seq, network, terms
    w.rates_current = true
  end
  return true
end

function _events!(rng, s, w, move::BatchedEventMoves, network, plan, stats)
  batches = _event_batch_count(move, length(plan))
  for i in 1:batches
    indices = view(plan, _event_batch(length(plan), batches, i))
    supported = _event_proposal!(rng, s, w, move, network, indices, stats)
    stats.events.support_failures += !supported
  end
  original = s.events
  if move.shift && _common_shift!(rng, s, w.model, stats.events)
    # The pre-shift score is current after batched moves. Reject a rounded
    # translation that materially changes the integrated hazard.
    ll, _, _ = _replay!(w, s.risk, s.events, stats.events)
    candidate = ll + logprior(s.risk, w.model.risk_priors)
    if abs(candidate - s.epidemic) <= sqrt(eps(Float64))
      s.epidemic = candidate
      w.rates_current = true
    else
      s.events = original
      stats.events.changes -= 1
    end
  end
end

function _common_shift!(rng, s, m, stats, rate_bound=0.0)
  # The epidemic likelihood and all parent weights depend only on relative
  # times. The shift helper enforces observation windows and preserves order.
  shifted = _shift_events(rng, s.events, m.event_extents, m.event_observations, rate_bound)
  stats.draws += 1
  shifted === s.events && return false
  stats.changes += 1
  s.events = shifted
  return true
end

function _network!(rng, s, w, ::ConditionalNetworkDraw, stats)
  rates, ids = _current_rates!(s, w, stats)
  network = generate(rng, TransmissionNetwork, rates, w.model, ids)
  terms = _parent_terms(w.model, network, rates, ids)
  isfinite(sum(terms)) || error("Sampled network has zero conditional probability")
  stats.draws += 1
  stats.changes += any(i -> _diagnostic_parent(s.network, i) != _diagnostic_parent(network, i), ids)
  s.network, s.terms = network, terms
end

function _network!(rng, s, w, move::ParentMove, stats)
  move.coupled && return
  rates, ids = _current_rates!(s, w, stats)
  isempty(ids) && return
  # The rates depend on parameters and dates. They are unchanged by
  # reassigning a parent, even though the current sequence score may change.
  for _ in 1:move.proposals
    stats.proposals += 1
    logu = log(rand(rng))
    id = sample(rng, ids)
    network = generate(rng, TransmissionNetwork, s.network, rates, w.model, [id])
    if _diagnostic_parent(s.network, id) == _diagnostic_parent(network, id)
      stats.accepted += 1
      continue
    end
    # One recipient is chosen uniformly from a fixed set. Both its source
    # probability and the reverse probability cancel. Only the tree changes.
    seq = _sequence_score(w.model, s.events, network, s.substitution, stats)
    if !isfinite(seq)
      stats.support_failures += 1
    elseif logu <= seq - s.sequence
      stats.accepted += 1
      stats.changes += 1
      s.terms = _parent_terms(w.model, network, rates, ids)
      s.network, s.sequence = network, seq
    end
  end
  if move.exchanges > 0
    _exchange_parents!(rng, s, w.model, rates, ids, move.exchanges, stats)
  end
end

function _sweep!(rng, mc, w, sampler, covariances, until)
  stats = _SweepStats(mc.iterations + 1, sampler.joint_parameters)
  s = _current(mc, w, stats.risk)
  start = time_ns()
  plan = _event_plan(rng, sampler.event_times, s.events, w.model.starting_states)
  stats.events.seconds = (time_ns() - start) * 1e-9
  _parameters!(rng, mc, s, w, sampler, covariances, stats, until)
  start = time_ns()
  _events!(rng, s, w, sampler.event_times, sampler.transmission_network, plan, stats)
  stats.events.seconds += (time_ns() - start) * 1e-9
  start = time_ns()
  _network!(rng, s, w, sampler.transmission_network, stats.network)
  stats.network.seconds = (time_ns() - start) * 1e-9
  return _save!(mc, s, stats)
end

# Direct update! calls take fixed covariances. iterate! performs adaptation
# after the same sweep and reuses the workspaces across iterations.
function _fixed_sweep!(rng, mc::MarkovChain{S}, mcmc, covariances, σ;
                       transmission_rate_cache=nothing, likelihood_workspace=nothing,
                       kwargs...) where S
  sampler = _legacy_sampler(mcmc, σ; kwargs...)
  work = likelihood_workspace === nothing ? LikelihoodWorkspace(S, individuals(mcmc.population)) :
                                            likelihood_workspace
  # Keep the caller's two caches distinct even if the first risk proposal
  # is outside prior support and can be rejected before a likelihood call.
  if transmission_rate_cache !== nothing && work.proposal_cache === nothing
    work.proposal_cache = TransmissionRateCache(individuals(mcmc.population))
  end
  return _sweep!(rng, mc, _SweepWork(mcmc, work, transmission_rate_cache, false),
                 sampler, covariances, 0)
end

function update!(rng::AbstractRNG, mc::MarkovChain{S,M}, mcmc::MCMC{S,M},
                 Σ::Matrix{Float64}, σ::Float64; kwargs...) where {S, M <: TNILM}
  return _fixed_sweep!(rng, mc, mcmc, (Σ,), σ; kwargs...)
end
function update!(rng::AbstractRNG, mc::MarkovChain{S,M}, mcmc::MCMC{S,M},
                 Σrp::Matrix{Float64}, Σsm::Matrix{Float64}, σ::Float64;
                 kwargs...) where {S, M <: PhyloILM}
  return _fixed_sweep!(rng, mc, mcmc, (Σrp, Σsm), σ; kwargs...)
end
update!(mc::MarkovChain, args...; kwargs...) = update!(_default_rng(), mc, args...; kwargs...)
