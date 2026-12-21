# A valid decision can leave all parameters, dates or parents unchanged.
# Keep infeasible attempts distinct from ordinary Metropolis rejection.
function _tally!(chain, label, kind, accepted, changed, started; feasible=true)
  counters = get!(() -> _MoveStats(kind), chain.stats, label)
  outcome = !feasible ? :infeasible : accepted ? :accepted : :rejected
  _count_move!(counters, outcome, changed, started)
end

_changed_risks(a, b) = a !== b && !isequal(_risk_groups(a), _risk_groups(b))
_changed_dates(a, b) = a !== b && (!isequal(a.infection, b.infection) ||
  !isequal(a.exposure, b.exposure) || !isequal(a.removal, b.removal))
_changed_links(a, b) = a !== b && (a.external != b.external || a.internal != b.internal)

# Partition without dropping the remainder when the event count is not divisible.
_event_batch(n::Integer, batches::Integer, batch::Integer) =
  (fld(n * (batch-1), batches)+1):fld(n * batch, batches)

# Reuse the reference replay, without overwriting proposed source weights
# or the pair cache. Both calls use the same legacy endpoints and order.
function _course_reference(work, m, rp, events)
  process = _course_process(work.course.event_rates, m.risk_functions, m.population,
                            m.starting_states, nothing)
  path = _ordered_events(work, events)
  ll = _path_logdensity!(work, process, path, (risk=rp,);
                         window=process.window, accumulator=_ExactRate)
  return ll + _ExactRate(logprior(rp, m.risk_priors))
end

function _course_difference(work, m, old, rp, events, proposed, q, h,
                            sm=nothing, next_sm=nothing, sequence=0.0)
  _wide_replay(old) || return proposed - old
  difference = _course_reference(work, m, q, h) - _course_reference(work, m, rp, events)
  if sm !== nothing
    # The candidate sequence likelihood enters only after screening.
    difference += logprior(next_sm, m.substitution_model_prior) -
                  logprior(sm, m.substitution_model_prior) - sequence
  end
  return Float64(difference)
end

# A callback owns one transition targeting the risk conditional. Its
# probes can visit many parameter vectors, so none may use the retained
# rate cache. Score the returned vector afresh, even if it was probed.
function _update_risk(rng, update, m, rp, events, network, work, initial_base)
  offset = _wide_replay(initial_base) ? _course_reference(work, m, rp, events) : nothing
  function evaluate(x, cache)
    x isa AbstractVector{<:Real} || throw(ArgumentError("Expected a risk parameter vector"))
    candidate = _like(rp, Vector{Float64}(x))
    prior = logprior(candidate, m.risk_priors)
    isfinite(prior) || return nothing
    ll, rates, ids = loglikelihood(candidate, m.risk_functions, events, m.population,
      m.starting_states; workspace=work, transmission_rate_cache=cache)
    base = prior + ll
    isfinite(base) && _has_network_support(rates, m.transmission_network_prior, ids) || return nothing
    terms = network === nothing ? nothing : _network_logprobabilities(
      network, rates, m.transmission_network_prior, ids, m.starting_states)
    score = terms === nothing ? base : base + sum(terms)
    isfinite(score) || return nothing
    return (risk=candidate, base=base, terms=terms, score=score)
  end
  function logdensity(x)
    probe = evaluate(x, nothing)
    probe === nothing && return -Inf
    offset === nothing && return probe.score
    relative = _course_reference(work, m, probe.risk, events) - offset
    return Float64(relative) + (probe.terms === nothing ? 0.0 : sum(probe.terms))
  end
  x = update(rng, logdensity, convert(Vector{Float64}, rp))
  cache = _proposal_cache!(work, individuals(events))
  accepted = evaluate(x, cache)
  accepted === nothing &&
    throw(ArgumentError("risk_update returned parameters outside the conditional support"))
  return accepted.risk, accepted.base, accepted.terms, cache
end

function _course_transition(rng::AbstractRNG, mc::MarkovChain{T, M},
                 mcmc::MCMC{T, M}, Σ::Array{Float64, 2}, σ::Union{Float64,SIRTimeGibbs};
                 condition_on_network::Bool=σ isa SIRTimeGibbs, risk_update=nothing,
                 event_batches::Union{Nothing,Int64}=nothing,
                 transmission_rate_cache::Union{Nothing, TransmissionRateCache}=nothing,
                 likelihood_workspace::Union{Nothing, LikelihoodWorkspace{T}}=nothing) where {
                 T <: DiseaseStateSequence, M <: _NonSequenceILM}
  conventional = M == ILM
  conventional && (condition_on_network || σ isa SIRTimeGibbs) &&
    throw(ArgumentError("Network-conditioned moves require a TNILM"))
  work = likelihood_workspace === nothing ? LikelihoodWorkspace(T, individuals(mcmc.population), M) : likelihood_workspace
  conventional == (work.course.transmission_rates === nothing) || throw(ArgumentError("Wrong workspace for $M"))
  new_terms = _ensure_course_score!(mc, mcmc)
  new_tr_cache = transmission_rate_cache
  new_events = getfield(mc.current, :history)
  new_rp = mc.current.parameters.risk
  new_network = conventional ? nothing : getfield(mc.current, :sources)
  new_base = mc.log_base_posterior
  if σ isa SIRTimeGibbs
    plan = _sir_plan(rng, mcmc, new_events, condition_on_network, event_batches)
    event_batches = 0
  else
    aug_order = _date_order(rng,new_events,mcmc.event_extents)
    event_batches = min(something(event_batches, 1), length(aug_order))
    event_batches < 0 && throw(ArgumentError("Cannot have negative amount of event batches"))
  end
  if risk_update !== nothing
    started = time_ns()
    before = new_rp
    network = condition_on_network ? new_network : nothing
    new_rp, new_base, new_terms, new_tr_cache =
      _update_risk(rng, risk_update, mcmc, new_rp, new_events, network, work, new_base)
    _tally!(mc, "risk_update", :callback, true, _changed_risks(new_rp, before), started)
  end
  children = condition_on_network && event_batches > 0 ? _children(new_network) : nothing
  rates_match = risk_update !== nothing
  first_step = risk_update === nothing ? 1 : 2
  for i = first_step:(1 + event_batches)
    started = time_ns()
    rates_match = false
    log_proposal_ratio = 0.0
    if i == 1
      proposed_events = new_events
      proposed_rp = generate(rng, RiskParameters{T}, new_rp, Σ)
      proposed_tr_cache = _proposal_cache!(work, individuals(new_events))
    else
      batch_indices = aug_order[_event_batch(length(aug_order), event_batches, i-1)]
      network = condition_on_network ? new_network : nothing
      proposed_events, log_forward = _propose_events(rng, new_events, batch_indices,
        σ, mcmc.event_extents, mcmc.event_observations, network, children)
      log_proposal_ratio = _event_logproposal(new_events, proposed_events, batch_indices,
        σ, mcmc.event_extents, mcmc.event_observations, network, children) - log_forward
      proposed_rp = new_rp
      proposed_tr_cache = new_tr_cache
    end
    log_uniform = log(rand(rng))
    proposed_base = -Inf
    proposed_terms = new_terms
    log_acceptance = -Inf
    proposed_prior = logprior(proposed_rp, mcmc.risk_priors)
    if isfinite(proposed_prior) && isfinite(log_proposal_ratio)
      likelihood, proposed_tr, proposed_tx = loglikelihood(proposed_rp, mcmc.risk_functions,
        proposed_events, mcmc.population, mcmc.starting_states;
        transmission_rate_cache=proposed_tr_cache, workspace=work)
      if isfinite(likelihood) && _has_network_support(proposed_tr, mcmc.transmission_network_prior, proposed_tx)
        proposed_base = proposed_prior + likelihood
        log_acceptance = _course_difference(work, mcmc, new_base, new_rp, new_events,
                                            proposed_base, proposed_rp, proposed_events) + log_proposal_ratio
        if condition_on_network
          proposed_terms = _network_logprobabilities(new_network, proposed_tr,
            mcmc.transmission_network_prior, proposed_tx, mcmc.starting_states)
          log_acceptance += _retained_network_logratio(proposed_terms, new_terms, Int[])
        end
      end
    end
    feasible = isfinite(proposed_base) && isfinite(log_acceptance)
    accepted = feasible && log_uniform <= log_acceptance
    changed = accepted && (_changed_risks(new_rp, proposed_rp) || _changed_dates(new_events, proposed_events))
    _tally!(mc, i == 1 ? "Risk" : "Dates", :mh, accepted, changed, started; feasible=feasible)
    if accepted
      @debug "MCMC proposal accepted" log_acceptance
      rates_match = true
      new_rp, new_events, new_tr_cache = proposed_rp, proposed_events, proposed_tr_cache
      new_base, new_terms = proposed_base, proposed_terms
    else
      @debug "MCMC proposal rejected" log_acceptance
    end
  end
  if conventional
    # No latent parents, pair cache, or conditional source term in this chain.
    return _course_draw(mcmc, new_events, new_rp, nothing, nothing,
                            new_base, nothing, 0.0)
  end
  if σ isa SIRTimeGibbs
    new_events = _sir_times(rng, σ, mcmc, new_rp, new_events, new_network, new_tr_cache, plan, mc)
    # Both the marginal score and the eligible parents depend on the new dates.
    ll, rates, transmissions = loglikelihood(new_rp, mcmc.risk_functions, new_events,
      mcmc.population, mcmc.starting_states; transmission_rate_cache=new_tr_cache, workspace=work)
    new_base = logprior(new_rp, mcmc.risk_priors) + ll
    isfinite(new_base) || error("SIR time update left the epidemic support")
  elseif rates_match
    rates, transmissions = work.course.transmission_rates, work.course.transmissions
  else
    _, rates, transmissions = loglikelihood(new_rp, mcmc.risk_functions, new_events,
      mcmc.population, mcmc.starting_states; loglikelihood_output=false,
      transmission_rate_cache=new_tr_cache, workspace=work)
  end
  # A full conditional network draw is a Gibbs step in either TNILM mode.
  started = time_ns()
  previous = new_network
  new_network = generate(rng, TransmissionNetwork, rates, mcmc, transmissions)
  _tally!(mc, "Sources", :gibbs, true, _changed_links(previous, new_network), started)
  new_terms = _network_logprobabilities(new_network, rates, mcmc.transmission_network_prior,
                                        transmissions, mcmc.starting_states)
  isfinite(sum(new_terms)) || error("Sampled network has zero conditional probability")
  _retain_cache!(transmission_rate_cache, new_tr_cache)
  return _course_draw(mcmc, new_events, new_rp, nothing, new_network,
                          new_base, new_terms, 0.0)
end

# Given the dates and parents, changing the substitution parameters only
# affects their prior and the sequence likelihood. The risk step below
# can reuse the resulting sequence score while those dates and parents hold.
function _update_substitution(rng, m, events, network, sm, Σsm, base, genetics, target=GeneticTarget())
  part, sequences = _legacy_sequence_part(events, m.event_observations, network)
  sequence = _course_genetic_score!(genetics, part, sm, sequences)
  _finish_genetic_proposal!(genetics, true)
  candidate = generate(rng, m.substitution_model, sm, Σsm)
  prior_ratio = logprior(candidate, m.substitution_model_prior) -
                logprior(sm, m.substitution_model_prior)
  log_uniform = log(rand(rng))
  if isfinite(prior_ratio) && log_uniform <= prior_ratio - _sequence_term(target, sequence)
    proposed = _course_genetic_score!(genetics, part, candidate, sequences)
    change = prior_ratio + (proposed - sequence)
    ratio = prior_ratio + _sequence_term(target, proposed - sequence)
    if isfinite(base + change) && log_uniform <= ratio
      _finish_genetic_proposal!(genetics, true)
      return candidate, base + change, proposed, true, true
    end
  end
  _finish_genetic_proposal!(genetics, false)
  return sm, base, sequence, false, isfinite(prior_ratio)
end

function _course_transition(rng::AbstractRNG, mc::MarkovChain{T, M},
                 mcmc::MCMC{T, M}, Σrp::Array{Float64, 2}, Σsm::Array{Float64, 2}, σ::Float64,
                 target::GeneticTarget=GeneticTarget();
                 event_batches::Int64=1,
                 transmission_rate_cache::Union{Nothing, TransmissionRateCache}=nothing,
                 DA_couple::Bool=false,
                 split_parameters::Bool=false, risk_update=nothing,
                 likelihood_workspace::Union{Nothing, LikelihoodWorkspace{T}}=nothing) where {
                 T <: DiseaseStateSequence, M <: PhyloILM}
  risk_update === nothing || split_parameters ||
    throw(ArgumentError("A PhyloILM risk_update requires split_parameters=true"))
  work = likelihood_workspace === nothing ? LikelihoodWorkspace(T, individuals(mcmc.population)) : likelihood_workspace
  work.genetics === nothing && (work.genetics = _GeneticCache())
  genetics = work.genetics
  new_terms = _ensure_course_score!(mc, mcmc)
  new_tr_cache = transmission_rate_cache
  new_events, new_rp = getfield(mc.current, :history), mc.current.parameters.risk
  new_sm, new_network = mc.current.parameters.substitution, getfield(mc.current, :sources)
  new_base = mc.log_base_posterior
  sequence = mc.current.score.genetic
  aug_order = _date_order(rng,new_events,mcmc.event_extents)
  event_batches < 0 && throw(ArgumentError("Cannot have negative amount of event batches"))
  event_batches = min(event_batches, length(aug_order))
  if split_parameters
    started = time_ns()
    before_sm = new_sm
    new_sm, new_base, sequence, accepted, feasible =
      _update_substitution(rng, mcmc, new_events, new_network, new_sm, Σsm, new_base, genetics, target)
    _tally!(mc, "Substitution", :mh, accepted, !isequal(before_sm, new_sm), started; feasible=feasible)
    if risk_update !== nothing
      started = time_ns()
      before_rp = new_rp
      new_rp, risk_base, new_terms, new_tr_cache =
        _update_risk(rng, risk_update, mcmc, new_rp, new_events, new_network, work, new_base)
      _tally!(mc, "risk_update", :callback, true, _changed_risks(before_rp, new_rp), started)
      new_base = risk_base + logprior(new_sm, mcmc.substitution_model_prior) + sequence
    end
  end
  # Only uncoupled date batches keep the same parents throughout the sweep.
  children = !DA_couple && event_batches > 0 ? _children(new_network) : nothing
  steps = DA_couple ? 1 + event_batches : 2 + event_batches
  first_step = risk_update === nothing ? 1 : 2
  for i = first_step:steps
    started = time_ns()
    feasible = false
    log_proposal_ratio = 0.0
    redrawn = Int[]
    time_batch = 1 < i < event_batches + 2
    if i == 1
      proposed_events = new_events
      proposed_rp = generate(rng, RiskParameters{T}, new_rp, Σrp)
      proposed_sm = split_parameters ? new_sm : generate(rng, mcmc.substitution_model, new_sm, Σsm)
      proposed_tr_cache = _proposal_cache!(work, individuals(new_events))
    elseif time_batch
      batch_indices = aug_order[_event_batch(length(aug_order), event_batches, i-1)]
      proposed_events, log_forward = _propose_events(rng, new_events, batch_indices,
        σ, mcmc.event_extents, mcmc.event_observations, new_network, children)
      if DA_couple
        redrawn = [index for index in batch_indices if index <= individuals(new_events)]
      end
      proposed_rp, proposed_sm, proposed_tr_cache = new_rp, new_sm, new_tr_cache
    else
      proposed_events, proposed_rp = new_events, new_rp
      proposed_sm, proposed_tr_cache = new_sm, new_tr_cache
    end
    log_uniform = log(rand(rng))
    proposed_base = -Inf
    proposed_terms = new_terms
    proposed_network = new_network
    log_acceptance = -Inf
    proposed_prior = logprior(proposed_rp, mcmc.risk_priors) +
                     logprior(proposed_sm, mcmc.substitution_model_prior)
    if isfinite(proposed_prior)
      likelihood, rates, transmissions = loglikelihood(proposed_rp, mcmc.risk_functions,
        proposed_events, mcmc.population, mcmc.starting_states;
        transmission_rate_cache=proposed_tr_cache, workspace=work)
      if isfinite(likelihood) && _has_network_support(rates, mcmc.transmission_network_prior, transmissions)
        if !DA_couple && i == steps && !isempty(transmissions)
          redrawn = [sample(rng, transmissions)]
        end
        if !isempty(redrawn)
          proposed_network = generate(rng, TransmissionNetwork, new_network, rates, mcmc, redrawn)
        end
        if time_batch
          log_proposal_ratio = _event_logproposal(new_events, proposed_events, batch_indices,
            σ, mcmc.event_extents, mcmc.event_observations, proposed_network, children) - log_forward
        end
        proposed_terms = _network_logprobabilities(proposed_network, rates,
          mcmc.transmission_network_prior, transmissions, mcmc.starting_states)
        if isfinite(sum(proposed_terms)) && isfinite(log_proposal_ratio)
          proposed_base = proposed_prior + likelihood
          # Source probabilities cancel only for parents actually redrawn. This
          # includes the reverse network proposal under the old event history.
          correction = _retained_network_logratio(proposed_terms, new_terms, redrawn) + log_proposal_ratio
          # Keep new_base and the saved draw on the original scale. Only
          # the acceptance decision uses the replica's sequence weight.
          current_sequence = _sequence_term(target, sequence)
          current_base = target.power == 1 ? new_base : (new_base - sequence) + current_sequence
          log_acceptance = _course_difference(work, mcmc, current_base, new_rp, new_events,
                                              proposed_base, proposed_rp, proposed_events,
                                              new_sm, proposed_sm, current_sequence) + correction
          feasible = isfinite(log_acceptance)
          # Sequence log probabilities are nonpositive, so this is an upper bound.
          if isfinite(log_acceptance) && log_uniform <= log_acceptance
            if split_parameters && i == 1
              proposed_sequence = sequence
            else
              part, sequences = _legacy_sequence_part(proposed_events, mcmc.event_observations, proposed_network)
              proposed_sequence = _course_genetic_score!(genetics, part, proposed_sm, sequences)
            end
            feasible = isfinite(proposed_sequence)
            proposed_base += proposed_sequence
            log_acceptance += _sequence_term(target, proposed_sequence)
          else
            proposed_base = -Inf
          end
        end
      end
    end
    accepted = isfinite(proposed_base) && isfinite(log_acceptance) && log_uniform <= log_acceptance
    label = if i == 1
      split_parameters ? "Risk" : "Risk and substitution"
    elseif time_batch
      DA_couple ? "Dates and sources" : "Dates"
    else
      "Sources"
    end
    changed = accepted && (_changed_risks(new_rp, proposed_rp) || _changed_dates(new_events, proposed_events) ||
                           _changed_links(new_network, proposed_network) || !isequal(new_sm, proposed_sm))
    _tally!(mc, label, :mh, accepted, changed, started; feasible=feasible)
    _finish_genetic_proposal!(genetics, accepted)
    if accepted
      @debug "MCMC proposal accepted" log_acceptance
      new_rp, new_sm, new_events = proposed_rp, proposed_sm, proposed_events
      new_network, new_terms = proposed_network, proposed_terms
      sequence = proposed_sequence
      new_base, new_tr_cache = proposed_base, proposed_tr_cache
    else
      @debug "MCMC proposal rejected" log_acceptance
    end
  end
  _retain_cache!(transmission_rate_cache, new_tr_cache)
  return _course_draw(mcmc, new_events, new_rp, new_sm, new_network,
                      new_base, new_terms, sequence)
end

function _course_draw(fit, events, risk, substitution, network,
                      base, terms, genetic)
  prior = logprior(risk, fit.risk_priors)
  substitution === nothing || (prior += logprior(substitution, fit.substitution_model_prior))
  source = terms === nothing ? 0.0 : sum(terms)
  score = HistoryScore(base - prior - genetic, source, 0.0, prior, genetic)
  state = HistoryDraw(events, (risk=risk, substitution=substitution), network, score)
  return state, terms
end

function update!(rng::AbstractRNG, mc::MarkovChain{S}, args...; save_every::Integer=1,
                 kwargs...) where S<:DiseaseStateSequence
  save_every >= 0 || throw(ArgumentError("save_every must be nonnegative"))
  return _advance!(mc, _course_transition(rng, mc, args...; kwargs...), save_every)
end

update!(mc::MarkovChain, args...; kwargs...) = update!(_default_rng(), mc, args...; kwargs...)
