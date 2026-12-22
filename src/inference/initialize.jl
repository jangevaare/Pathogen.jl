function _initialization_attempt(rng::AbstractRNG, fit::MCMC{S,M}, best::Float64,
                                 workspace=nothing) where {S<:DiseaseStateSequence,M<:AbstractILM}
  events = generate(rng, Events, fit)
  isfinite(_course_observation_score(fit,events)) || return nothing
  rp = generate(rng, RiskParameters, fit)
  sm = M === PhyloILM ? _prior_substitution(rng,fit) : nothing
  M === PhyloILM && sm === nothing && return nothing
  p = (risk=rp, substitution=sm)
  prior = _parameter_prior(p, fit.problem.priors)
  isfinite(prior) || return nothing
  workspace === nothing && (workspace = LikelihoodWorkspace(S, individuals(fit.population), M))
  epidemic, rates, ids = _case_likelihood(fit, rp, events, workspace, nothing)
  # The case set and dimension are fixed. Conditional parent and sequence
  # probabilities cannot raise the score after this point.
  prior + epidemic > best || return nothing
  _has_network_support(rates, fit.transmission_network_prior, ids) || return nothing
  network = M === ILM ? nothing : generate(rng, TransmissionNetwork, rates, fit, ids)
  terms = _case_terms(fit, network, rates, ids)
  source = terms === nothing ? 0.0 : sum(terms)
  prior + epidemic + source > best || return nothing
  sequence = M === PhyloILM ? _genetic_score(fit.problem.model,events,p,network) : 0.0
  score = HistoryScore(epidemic, source, 0., prior, sequence)
  sum(score) > best && isfinite(sum(score)) || return nothing
  d = HistoryDraw(events, p, network, score)
  return _scored_chain(fit,d,nothing; terms=terms)
end

function initialize(rng::AbstractRNG, ::Type{MarkovChain},
                    mcmc::MCMC{S, M},
                    progress_channel::Union{Nothing, RemoteChannel}=nothing;
                    attempts::Int64=1000, progress::Bool=true) where {
                    S <: DiseaseStateSequence,
                    M <: AbstractILM}
  if attempts <= 0
    throw(ErrorException("Must have at least 1 initialization attempt"))
  end
  # Each attempt consumes the rates before returning. The saved chain owns
  # its sampled network and log probabilities, so this buffer can be reused.
  workspace = LikelihoodWorkspace(S, individuals(mcmc.population), M)
  max_lposterior = -Inf
  markov_chain = nothing
  pmeter = progress && progress_channel === nothing ? Progress(attempts; desc="Initialization progress") : nothing
  for i in 1:attempts
    initialization = _initialization_attempt(rng, mcmc, max_lposterior, workspace)
    if initialization !== nothing
      markov_chain = initialization
      max_lposterior = markov_chain.log_posterior[1]
    end
    pmeter === nothing || next!(pmeter)
    progress_channel === nothing || put!(progress_channel, true)
  end
  pmeter === nothing || finish!(pmeter)
  if markov_chain !== nothing
    markov_chain.chain_rng = MersenneTwister(rand(rng, UInt64))
  end
  return markov_chain
end

initialize(::Type{MarkovChain}, args...; kwargs...) = initialize(_default_rng(), MarkovChain, args...; kwargs...)
_initialization_attempt(mcmc::MCMC, max_lposterior::Float64) = _initialization_attempt(_default_rng(), mcmc, max_lposterior)
