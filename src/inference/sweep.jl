# Work on a new record. Its arrays refer to the last accepted draw until a
# block replaces them, so a rejected proposal cannot mutate saved histories.
mutable struct _Current{S <: DiseaseStateSequence}
  events::Events{S}
  network::TransmissionNetwork
  risk::RiskParameters{S}
  substitution::Union{Nothing, NucleicAcidSubstitutionModel}
  epidemic::Float64          # epidemic likelihood and risk prior
  sequence::Float64          # sequence likelihood alone
  substitution_prior::Float64
  terms::Vector{Float64}     # conditional log probabilities for the parents
end

# Rates and the transmission list are borrowed from the last replay. A
# rejected proposal can overwrite these buffers even when the risk cache
# still describes the accepted parameters.
mutable struct _SweepWork{S <: DiseaseStateSequence,M <: ILM}
  model::MCMC{S,M}
  scratch::LikelihoodWorkspace{S}
  cache::Union{Nothing, TransmissionRateCache}
  rates_current::Bool
end

function _tree_data(m, events, network)
  tree, nodes = generate(Tree, events, m.event_observations, network)
  data = Dict{Int64, RNASeq}()
  for i in eachindex(nodes)
    nodes[i] === nothing && continue
    sequence = m.event_observations.seq[i]
    sequence === nothing &&
      throw(ArgumentError("PhyloILM needs a sequence for observed individual $i"))
    data[nodes[i]] = sequence
  end
  return tree, data
end

function _sequence_score(m, events, network, sm, stats)
  stats.sequence_calls += 1
  tree, data = _tree_data(m, events, network)
  return PhyloModels.loglikelihood(tree, sm, data)
end

function _current(mc::MarkovChain{S}, w, stats) where S
  terms = _ensure_network_probabilities!(mc, w.model, w.scratch, w.cache)
  events, network = mc.events[end], mc.transmission_network[end]
  sm = mc.substitution_model === nothing ? nothing : mc.substitution_model[end]
  prior = sm === nothing ? 0.0 : logprior(sm, w.model.substitution_model_prior)
  sequence = if sm === nothing
    0.0
  elseif mc.sequence_loglikelihood === nothing
    _sequence_score(w.model, events, network, sm, stats)
  else
    mc.sequence_loglikelihood
  end
  w.rates_current = false
  return _Current{S}(events, network, mc.risk_parameters[end], sm,
                     mc.log_base_posterior - sequence - prior, sequence, prior, terms)
end

function _save!(mc, s, stats)
  _count_changes!(stats, mc, s.events, s.network)
  mc.log_base_posterior = s.epidemic + s.sequence + s.substitution_prior
  mc.network_logprobabilities = s.terms
  push!(mc.events, s.events)
  push!(mc.transmission_network, s.network)
  push!(mc.risk_parameters, s.risk)
  if s.substitution !== nothing
    mc.sequence_loglikelihood = s.sequence
    push!(mc.substitution_model, s.substitution)
  end
  push!(mc.log_posterior, mc.log_base_posterior + sum(s.terms))
  push!(mc.statistics, stats)
  mc.iterations += 1
  return mc
end

function _replay!(w, risk, events, stats; cache=w.cache, score=true)
  m = w.model
  stats.likelihood_calls += 1
  w.rates_current = false
  return loglikelihood(risk, m.risk_functions, events, m.population, m.starting_states;
                       workspace=w.scratch, transmission_rate_cache=cache,
                       loglikelihood_output=score)
end

function _current_rates!(s, w, stats)
  if !w.rates_current
    _replay!(w, s.risk, s.events, stats; score=false)
    w.rates_current = true
  end
  return w.scratch.transmission_rates, w.scratch.transmissions
end

function _parent_terms(m, network, rates, ids)
  return _network_logprobabilities(network, rates, m.transmission_network_prior,
                                   ids, m.starting_states)
end

struct _RiskProposal{S <: DiseaseStateSequence}
  risk::RiskParameters{S}
  epidemic::Float64
  terms::Vector{Float64}
end

# The proposal cache belongs to the most recently evaluated candidate. A
# block such as slice sampling may evaluate many candidates and return one
# other than the last. Check its value before installing that cache.
mutable struct _RiskScore{S <: DiseaseStateSequence,W}
  work::W
  current::_Current{S}
  conditioned::Bool
  stats::_BlockStats
  candidate::Union{Nothing, _RiskProposal{S}}
end
_risk_score(s, conditioned) = s.epidemic + (conditioned ? sum(s.terms) : 0.0)
_same_parameters(risk, x) = length(risk) == length(x) && all(i -> risk[i] == x[i], eachindex(x))

function (t::_RiskScore{S})(x) where S
  w, s = t.work, t.current
  _same_parameters(s.risk, x) && return _risk_score(s, t.conditioned)
  if t.candidate !== nothing && _same_parameters(t.candidate.risk, x)
    return _risk_score(t.candidate, t.conditioned)
  end
  t.candidate = nothing
  rp = _like(s.risk, x)
  prior = logprior(rp, w.model.risk_priors)
  isfinite(prior) || return -Inf
  cache = _proposal_cache!(w.scratch, individuals(s.events))
  ll, rates, ids = _replay!(w, rp, s.events, t.stats; cache=cache)
  isfinite(ll) && _has_network_support(rates, w.model.transmission_network_prior, ids) || return -Inf
  terms = t.conditioned ? _parent_terms(w.model, s.network, rates, ids) : s.terms
  t.candidate = _RiskProposal{S}(rp, ll + prior, terms)
  return _risk_score(t.candidate, t.conditioned)
end

function _accept_risk!(t::_RiskScore, x)
  s, w = t.current, t.work
  _same_parameters(s.risk, x) && return false
  isfinite(t(x)) || throw(ArgumentError("The risk update returned an unsupported value"))
  s.risk, s.epidemic, s.terms = t.candidate.risk, t.candidate.epidemic, t.candidate.terms
  _retain_cache!(w.cache, w.scratch.proposal_cache)
  w.rates_current = true
  return true
end

_sm_vector(sm) = Float64[getproperty(sm, name) for name in propertynames(sm)]

mutable struct _SubstitutionScore{D,W}
  current::D
  work::W
  stats::_BlockStats
  tree_data::Union{Nothing, Tuple{PhyloModels.LikelihoodWorkspace,Dict{Int64,RNASeq}}}
  candidate::Union{Nothing, NucleicAcidSubstitutionModel}
  prior::Float64
  sequence::Float64
end

function (t::_SubstitutionScore)(x)
  s, m = t.current, t.work.model
  _same_parameters(s.substitution, x) && return s.sequence + s.substitution_prior
  if t.candidate !== nothing && _same_parameters(t.candidate, x)
    return t.sequence + t.prior
  end
  t.candidate = m.substitution_model(x, safe=false)
  t.prior = logprior(t.candidate, m.substitution_model_prior)
  if !isfinite(t.prior)
    t.sequence = -Inf
    return -Inf
  end
  # Reuse partial-likelihood buffers only within this conditional. A new
  # history or parent may change the topology, leaf IDs and pattern groups.
  if t.tree_data === nothing
    tree, data = _tree_data(m, s.events, s.network)
    t.tree_data = PhyloModels.LikelihoodWorkspace(tree, data), data
  end
  workspace, data = t.tree_data
  t.stats.sequence_calls += 1
  t.sequence = PhyloModels.loglikelihood!(workspace, t.candidate, data)
  return t.sequence + t.prior
end

function _accept_substitution!(t, x)
  s = t.current
  _same_parameters(s.substitution, x) && return false
  isfinite(t(x)) || throw(ArgumentError("The substitution update returned an unsupported value"))
  s.substitution, s.sequence, s.substitution_prior = t.candidate, t.sequence, t.prior
  return true
end

function _record_step!(stats, result, changed)
  if result.accepted === nothing
    stats.draws += 1
  else
    stats.proposals += 1
    stats.accepted += result.accepted
  end
  stats.changes += changed
  if :info in keys(result)
    # A custom step may reuse diagnostic arrays as part of its next state.
    stats.info = isbits(result.info) ? result.info : deepcopy(result.info)
    if :support_failure in keys(result.info)
      stats.support_failures += result.info.support_failure
    end
  end
  return result.state
end

function _parameters!(rng, mc, s, w, sampler, covariances, stats, until)
  start = time_ns()
  conditioned = _conditioned(sampler.transmission_network)
  risk = _RiskScore(w, s, conditioned, stats.risk, nothing)
  x = convert(Vector{Float64}, s.risk)
  if stats.joint
    # A joint random walk has one decision. In particular, the current
    # parent probabilities must be included in the risk part of this ratio.
    proposed = isempty(x) ? x : rand(rng, MvNormal(x, covariances[1]))
    sm = generate(rng, w.model.substitution_model, s.substitution, covariances[2])
    logu = log(rand(rng))
    pr = logprior(sm, w.model.substitution_model_prior)
    score = isfinite(pr) ? risk(proposed) : -Inf
    stats.risk.proposals += 1
    if isfinite(score)
      delta = score - _risk_score(s, true) + pr - s.substitution_prior - s.sequence
      # A sequence probability is at most one. No partial epidemic score
      # has that property.
      if logu <= delta
        sequence = _sequence_score(w.model, s.events, s.network, sm, stats.risk)
        if isfinite(sequence) && logu <= delta + sequence
          changed = _accept_risk!(risk, proposed) || !_same_parameters(s.substitution, _sm_vector(sm))
          s.substitution, s.sequence, s.substitution_prior = sm, sequence, pr
          stats.risk.accepted += 1
          stats.risk.changes += changed
        end
      end
    else
      stats.risk.support_failures += 1
    end
  elseif !isempty(x)
    target = ParameterTarget(risk, w.model.risk_priors)
    result = parameter_step(rng, sampler.risk_parameters, target, x, mc.risk_state;
                            covariance=covariances[1], iteration=stats.iteration, adapt_until=until)
    mc.risk_state = _record_step!(stats.risk, result, _accept_risk!(risk, result.parameters))
  end
  stats.risk.seconds = (time_ns() - start) * 1e-9

  if !stats.joint && s.substitution !== nothing
    start = time_ns()
    score = _SubstitutionScore(s, w, stats.substitution, nothing, nothing, -Inf, -Inf)
    target = ParameterTarget(score, w.model.substitution_model_prior)
    x = _sm_vector(s.substitution)
    result = parameter_step(rng, sampler.substitution_parameters, target, x, mc.substitution_state;
                            covariance=covariances[2], iteration=stats.iteration, adapt_until=until)
    changed = _accept_substitution!(score, result.parameters)
    mc.substitution_state = _record_step!(stats.substitution, result, changed)
    stats.substitution.seconds = (time_ns() - start) * 1e-9
  end
end
