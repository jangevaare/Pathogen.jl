# The compact courses keep their historical conditioning on the first
# finite event and fixed set of observed cases. A hard delay bound contributes
# zero within its support. It is not a fitted report-delay density.
function _course_observation_score(m::MCMC{S}, events) where S
  obs, ee = m.event_observations, m.event_extents
  for i in eachindex(obs.infection)
    pending = false
    for edge in _course(S)
      pending = pending || edge.from == m.starting_states[i]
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
        lo, hi = _bounds(i, state, ee, obs, events)
        lo <= t <= hi || return -Inf
      end
    end
  end
  return 0.0
end

"""
    replay(fit::MCMC, chain, row=length(chain)+1)

Recompute the components of a saved SI, SIR, SEI or SEIR draw. This
uses the one-pass convention, including the first-event conditioning,
hard observation bounds and any source or genetic terms. Row one is the
initial state. Conventional fits need no pairwise storage.
"""
function replay(m::MCMC{S,M}, mc::MarkovChain{S,M}, row::Integer=length(mc)+1) where {S,M}
  rp, events = mc.risk_parameters[row], mc.events[row]
  work = LikelihoodWorkspace(S, individuals(m.population), M)
  epidemic, tr, tx = loglikelihood(rp, m.risk_functions, events, m.population,
                                    m.starting_states; workspace=work)
  prior = logprior(rp, m.risk_priors)
  observation = _course_observation_score(m, events)
  source, genetic = 0.0, 0.0
  if M != ContinuousTimeILM
    net = mc.transmission_network[row]
    source = sum(_network_logprobabilities(net, tr, m.transmission_network_prior, tx,
                                           m.starting_states))
    if M <: PhyloILM
      sm = mc.substitution_model[row]
      prior += logprior(sm, m.substitution_model_prior)
      if isfinite(source) && isfinite(epidemic) && isfinite(observation)
        tree, data = _sequence_data(events, m.event_observations, net)
        genetic = PhyloModels.loglikelihood(tree, sm, data)
      end
    end
  end
  return HistoryScore(epidemic, source, observation, prior, genetic)
end

function _retrospective_rates(m, mc, k, work)
  _, rates, ids = loglikelihood(mc.risk_parameters[k], m.risk_functions, mc.events[k],
    m.population, m.starting_states; loglikelihood_output=false, workspace=work)
  return rates, ids
end

"""
    sample_sources([rng,] fit::MCMC, chain, row=length(chain)+1)

Generate one transmission network conditional on a saved conventional
one-pass history and its parameters. Dense pairwise scratch is allocated
only when reconstruction is requested.
"""
function sample_sources(rng::AbstractRNG, m::MCMC{S,ContinuousTimeILM},
                        mc::MarkovChain{S,ContinuousTimeILM}, row::Integer=length(mc)+1) where S
  work = LikelihoodWorkspace(S, individuals(m.population))
  rates, ids = _retrospective_rates(m, mc, row, work)
  return generate(rng, TransmissionNetwork, m.starting_states, rates, nothing, ids)
end

sample_sources(m::MCMC{S,ContinuousTimeILM}, mc::MarkovChain{S,ContinuousTimeILM},
               row::Integer=length(mc)+1) where S = sample_sources(_default_rng(), m, mc, row)

"""
    source_probabilities(fit::MCMC; burnin=0, thin=1)

Return a `TNDistribution` of mean conditional source probabilities for
a conventional one-pass fit. All draws have the same case set. The
result and reconstruction workspace use dense pairwise storage.
"""
function source_probabilities(m::MCMC{S,ContinuousTimeILM}; burnin::Integer=0, thin::Integer=1) where S
  n = individuals(m.population)
  work = LikelihoodWorkspace(S, n)
  external, internal = zeros(n), zeros(n, n)
  count = 0
  isempty(m.markov_chains) && throw(ArgumentError("Start a chain first"))
  burnin >= 0 && thin > 0 || throw(ArgumentError("Invalid burnin or thin"))
  for mc in m.markov_chains
    burnin < length(mc.events) || throw(ArgumentError("Keep at least one draw per chain"))
    for k in (1+burnin):thin:length(mc.events)
      rates, ids = _retrospective_rates(m, mc, k, work)
      count += 1
      for i in ids
        total = sum(rates, i)
        total > 0 && isfinite(total) || throw(ArgumentError("No source support for person $i"))
        external[i] += rates.external[i] / total
        for j in 1:n
          internal[j, i] += rates.internal[j, i] / total
        end
      end
    end
  end
  external ./= count
  internal ./= count
  external[m.starting_states .!= State_S] .= 1.0
  return TNDistribution(external, internal)
end
