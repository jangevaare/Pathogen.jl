function _initialization_attempt(rng::AbstractRNG, mcmc::MCMC{S, M},
                                 max_lposterior::Float64, work=nothing) where {
                                 S <: DiseaseStateSequence,
                                 M <: ILM}
  events = generate(rng, Events, mcmc)
  rparams = generate(rng, RiskParameters, mcmc)
  lprior = logprior(rparams, mcmc.risk_priors)
  if M <: PhyloILM
    sm = generate(rng, mcmc.substitution_model, mcmc.substitution_model_prior)
    lprior += logprior(sm, mcmc.substitution_model_prior)
  end
  llikelihood, tr, tx = loglikelihood(rparams, mcmc.risk_functions, events,
                                      mcmc.population, mcmc.starting_states; workspace=work)
  base_posterior = llikelihood + lprior
  # Network and sequence log probabilities cannot increase this upper bound.
  base_posterior > max_lposterior || return nothing
  _has_network_support(tr, mcmc.transmission_network_prior, tx) || return nothing
  network = generate(rng, TransmissionNetwork, tr, mcmc, tx)
  terms = _network_logprobabilities(network, tr, mcmc.transmission_network_prior,
                                    tx, mcmc.starting_states)
  base_posterior + sum(terms) > max_lposterior || return nothing
  if M <: PhyloILM
    tree, leaf_data = _tree_data(mcmc, events, network)
    sequence = PhyloModels.loglikelihood(tree, sm, leaf_data)
    base_posterior += sequence
  end
  base_posterior + sum(terms) > max_lposterior || return nothing
  if M <: PhyloILM
    mc = MarkovChain{S, M}(events, network, rparams, sm, base_posterior;
                           network_logprobabilities=terms)
    mc.sequence_loglikelihood = sequence
    return mc
  else
    return MarkovChain{S, M}(events, network, rparams, base_posterior;
                             network_logprobabilities=terms)
  end
end

function initialize(rng::AbstractRNG, ::Type{MarkovChain}, mcmc::MCMC{S},
                    channel::Union{Nothing,RemoteChannel}=nothing;
                    attempts::Int=1000, progress::Bool=true) where S
  attempts > 0 || throw(ErrorException("Must have at least 1 initialization attempt"))
  best = nothing
  max_lposterior = -Inf
  work = LikelihoodWorkspace(S, individuals(mcmc.population))
  meter = progress && channel === nothing ? Progress(attempts; desc="Initialization progress") : nothing
  for i in 1:attempts
    candidate = _initialization_attempt(rng, mcmc, max_lposterior, work)
    if candidate !== nothing
      best = candidate
      max_lposterior = best.log_posterior[1]
    end
    channel === nothing || put!(channel, true)
    meter === nothing || next!(meter)
  end
  best === nothing && @error "Failed to initialize Markov Chain"
  return best
end

initialize(::Type{MarkovChain}, args...; kwargs...) = initialize(_default_rng(), MarkovChain, args...; kwargs...)
_initialization_attempt(mcmc::MCMC, max_lposterior::Float64) = _initialization_attempt(_default_rng(), mcmc, max_lposterior)
