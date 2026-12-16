function _initial_Σrp(mcmc::MCMC{S, M}) where {
                      S <: DiseaseStateSequence,
                      M <: ILM}
  rp = mcmc.risk_priors
  return Float64[i == j ? var(rp[i]) : 0.0 for i in 1:length(rp), j in 1:length(rp)]/(10 * length(rp))
end

function _initial_Σsm(mcmc::MCMC{S, M}) where {
                      S <: DiseaseStateSequence,
                      M <: PhyloILM}
  smp = mcmc.substitution_model_prior
  return Float64[i == j ? var(smp[i]) : 0.0 for i in 1:length(smp), j in 1:length(smp)]/(10 * length(smp))
end

function Base.convert(::Type{Matrix{Float64}}, sm::Vector{<:NucleicAcidSubstitutionModel})
  isempty(sm) && return Matrix{Float64}(undef, 0, 0)
  prop_names = propertynames(first(sm))
  return Float64[getproperty(item, θ) for item in sm, θ in prop_names]
end

# Regularize in the units of the starting proposal. A single absolute ridge
# can swamp a well-identified parameter whose scale is much smaller than one.
function _adapted_covariance(moments, initial, previous, regularization)
  fallback = previous === nothing ? initial : previous
  d = size(initial, 1)
  (d == 0 || OnlineStats.nobs(moments) < 2) && return fallback
  empirical = value(moments)
  # With no observed variation, keep a usable scale and try again later.
  any(i -> empirical[i, i] > eps(Float64) * initial[i, i], 1:d) || return fallback
  proposal = empirical * (2.38^2 / d) + regularization * initial
  return all(isfinite, proposal) && isposdef(proposal) ? proposal : fallback
end

function _adapt!(mc, m, sampler, initial, interval, until, regularization)
  i = mc.iterations
  (interval == 0 || i > until) && return
  # The initial row is not a sweep. Fitting one row at a time preserves even
  # an incomplete window on return to the caller, without double counting.
  refresh = i % interval == 0 || i == until
  if initial[1] !== nothing && !isempty(initial[1])
    x = convert(Vector{Float64}, mc.risk_parameters[end])
    OnlineStats.fit!(mc.Σrp, _adaptation_values(sampler.risk_parameters, m.risk_priors, x))
    if refresh
      mc.adapted_Σrp = _adapted_covariance(mc.Σrp, initial[1], mc.adapted_Σrp, regularization)
    end
  end
  if mc.Σsm !== nothing && initial[2] !== nothing && !isempty(initial[2])
    x = _sm_vector(mc.substitution_model[end])
    values = _adaptation_values(sampler.substitution_parameters, m.substitution_model_prior, x)
    OnlineStats.fit!(mc.Σsm, values)
    if refresh
      mc.adapted_Σsm = _adapted_covariance(mc.Σsm, initial[2], mc.adapted_Σsm, regularization)
    end
  end
end

_same_update(old, new) = isequal(old, new)
_same_update(a::T, b::T) where {T <: Union{AdaptiveMH,TransformedMH}} =
  isequal(a.covariance, b.covariance)
_same_update(a::SliceUpdate, b::SliceUpdate) =
  a.max_steps == b.max_steps && isequal(a.width, b.width)

# Do not mix empirical moments from natural and transformed coordinates or
# carry the state of a different sampler into this block.
function _prepare_updates!(mc, sampler)
  if !_same_update(mc.risk_update, sampler.risk_parameters)
    mc.risk_state = nothing
    mc.Σrp = OnlineStats.CovMatrix()
    mc.adapted_Σrp = nothing
  end
  mc.risk_update = sampler.risk_parameters
  if mc.Σsm !== nothing
    if !_same_update(mc.substitution_update, sampler.substitution_parameters)
      mc.substitution_state = nothing
      mc.Σsm = OnlineStats.CovMatrix()
      mc.adapted_Σsm = nothing
    end
    mc.substitution_update = sampler.substitution_parameters
  end
end

function _proposal_covariances(mc, initial, interval)
  rp = interval == 0 || mc.adapted_Σrp === nothing ? initial[1] : mc.adapted_Σrp
  mc.Σsm === nothing && return (rp,)
  sm = interval == 0 || mc.adapted_Σsm === nothing ? initial[2] : mc.adapted_Σsm
  return rp, sm
end

function _sweep_work(m::MCMC{S}) where S
  n = individuals(m.population)
  return _SweepWork(m, LikelihoodWorkspace(S, n), TransmissionRateCache(n), false)
end

function _advance!(rng, mc, work, sampler, initial, interval, until, regularization)
  proposal = _proposal_covariances(mc, initial, interval)
  _sweep!(rng, mc, work, sampler, proposal, until)
  _adapt!(mc, work.model, sampler, initial, interval, until, regularization)
  return mc
end

function _run_chain!(rng, mc::MarkovChain{S}, mcmc, n, initial, σ;
                     adapt_cov::Int=100, adapt_until::Int=typemax(Int),
                     regularization::Real=1e-6, progress::Bool=true,
                     progress_channel=nothing, kwargs...) where S
  if adapt_cov < 0
    @warn "Negative adapt_cov disables adaptation. Use adapt_cov=0 for a fixed proposal."
    adapt_cov = 0
  end
  adapt_until >= 0 || throw(ArgumentError("adapt_until must be nonnegative"))
  isfinite(regularization) && regularization >= 0 ||
    throw(ArgumentError("regularization must be finite and nonnegative"))
  n >= 0 || throw(ArgumentError("The number of sweeps must be nonnegative"))
  n == 0 && return mc
  meter = progress && progress_channel === nothing ? Progress(n; desc="MCMC progress") : nothing
  sampler = if σ isa EpidemicSampler
    isempty(kwargs) || throw(ArgumentError("Specify block settings in EpidemicSampler"))
    _resolve_sampler(mcmc, σ)
  else
    _legacy_sampler(mcmc, σ; kwargs...)
  end
  _prepare_updates!(mc, sampler)
  work = _sweep_work(mcmc)
  for i in 1:n
    _advance!(rng, mc, work, sampler, initial, adapt_cov, adapt_until, Float64(regularization))
    meter === nothing || next!(meter)
    progress_channel === nothing || put!(progress_channel, true)
    @logmsg LogLevel(-5000) "MCMC progress" progress=i/n
  end
  return mc
end

# Workers need the model inputs and their own chain. Sending the other chains'
# complete histories on every resume makes a long run needlessly expensive.
function _model_only(m::MCMC)
  args = (m.event_observations, m.event_extents, m.population, m.starting_states,
          m.risk_functions, m.risk_priors)
  if m.substitution_model === nothing
    return MCMC(args...; tnprior=m.transmission_network_prior)
  end
  return MCMC(args..., m.substitution_model, m.substitution_model_prior;
              tnprior=m.transmission_network_prior)
end

function _run_chains!(rng, mcmc, n, initial, σ; progress::Bool=true, kwargs...)
  chains = mcmc.markov_chains
  isempty(chains) && throw(ArgumentError("Call start! before iterate!"))
  n >= 0 || throw(ArgumentError("The number of sweeps must be nonnegative"))
  n == 0 && return mcmc
  if length(chains) == 1
    _run_chain!(rng, chains[1], mcmc, n, initial, σ; progress=progress, kwargs...)
    return mcmc
  end

  model = _model_only(mcmc)
  channel = progress ? RemoteChannel(()->Channel{Bool}(10), myid()) : nothing
  jobs = Future[]
  options = (; kwargs...)
  for mc in chains
    if mc.chain_rng === nothing
      mc.chain_rng = MersenneTwister(rand(rng, UInt64))
    end
    push!(jobs, @spawn try
      _run_chain!(mc.chain_rng, mc, model, n, initial, σ;
                  progress=false, progress_channel=channel, options...)
    finally
      channel === nothing || put!(channel, false)
    end)
  end
  if progress
    meter = Progress(n * length(chains); desc="MCMC progress")
    completed = 0
    while completed < length(jobs)
      if take!(channel)
        next!(meter)
      else
        completed += 1
      end
    end
    close(channel)
    finish!(meter)
  end
  mcmc.markov_chains = [fetch(job) for job in jobs]
  return mcmc
end

_initial_covariances(m::MCMC{S,M}) where {S, M <: TNILM} = (_initial_Σrp(m),)
_initial_covariances(m::MCMC{S,M}) where {S, M <: PhyloILM} = (_initial_Σrp(m), _initial_Σsm(m))

"""
    iterate!([rng,] mcmc, n, σ; event_batches=1, adapt_cov=100,
             adapt_until=typemax(Int), regularization=1e-6, progress=true, ...)

Append `n` completed sweeps. The standard deviation `σ` applies to event
times. Pass a risk covariance (and a substitution covariance for PhyloILM)
before `σ` to choose the initial parameter proposals.

With positive `adapt_cov`, update proposals every `adapt_cov` completed sweeps
and once at `adapt_until`. The latter is a cumulative sweep number. Set it to
the warmup length to freeze proposals for production. By default adaptation
continues. `regularization` adds a fraction of the initial covariance to the
scaled empirical covariance. `adapt_cov=0` uses the supplied or default fixed
proposal throughout the call.

For serial continuation, keep the same advancing RNG. With multiple chains
the first call seeds a separate stream for each chain and later calls resume
those streams. Use the same settings on both sides of a restart.
"""
function iterate!(rng::AbstractRNG, mcmc::MCMC, n::Int, σ::Float64; kwargs...)
  return _run_chains!(rng, mcmc, n, _initial_covariances(mcmc), σ; kwargs...)
end

function iterate!(rng::AbstractRNG, mc::MarkovChain{S,M}, mcmc::MCMC{S,M},
                  n::Int, σ::Float64; kwargs...) where {S,M}
  return _run_chain!(rng, mc, mcmc, n, _initial_covariances(mcmc), σ; kwargs...)
end

function iterate!(rng::AbstractRNG, mcmc::MCMC{S,M}, n::Int, Σrp::Matrix{Float64},
                  σ::Float64; kwargs...) where {S,M <: TNILM}
  return _run_chains!(rng, mcmc, n, (Σrp,), σ; kwargs...)
end

function iterate!(rng::AbstractRNG, mcmc::MCMC{S,M}, n::Int,
                  Σrp::Matrix{Float64}, Σsm::Matrix{Float64}, σ::Float64;
                  condition_on_network::Bool=false, kwargs...) where {S,M <: PhyloILM}
  return _run_chains!(rng, mcmc, n, (Σrp, Σsm), σ; kwargs...)
end

function iterate!(rng::AbstractRNG, mc::MarkovChain{S,M}, mcmc::MCMC{S,M},
                  n::Int, Σrp::Matrix{Float64}, σ::Float64,
                  channel::Union{Nothing,RemoteChannel}=nothing; kwargs...) where {S,M <: TNILM}
  return _run_chain!(rng, mc, mcmc, n, (Σrp,), σ; progress_channel=channel, kwargs...)
end

function iterate!(rng::AbstractRNG, mc::MarkovChain{S,M}, mcmc::MCMC{S,M},
                  n::Int, Σrp::Matrix{Float64}, Σsm::Matrix{Float64}, σ::Float64,
                  channel::Union{Nothing,RemoteChannel}=nothing; kwargs...) where {S,M <: PhyloILM}
  return _run_chain!(rng, mc, mcmc, n, (Σrp, Σsm), σ; progress_channel=channel, kwargs...)
end

function _initial_covariances(m::MCMC, sampler::EpidemicSampler)
  risk = _initial_covariance(sampler.risk_parameters, m.risk_priors)
  m.substitution_model === nothing && return (risk,)
  return risk, _initial_covariance(sampler.substitution_parameters, m.substitution_model_prior)
end

function iterate!(rng::AbstractRNG, m::MCMC, n::Int, sampler::EpidemicSampler; kwargs...)
  return _run_chains!(rng, m, n, _initial_covariances(m, sampler), sampler; kwargs...)
end

function iterate!(rng::AbstractRNG, mc::MarkovChain{S,M}, m::MCMC{S,M},
                  n::Int, sampler::EpidemicSampler; kwargs...) where {S,M}
  return _run_chain!(rng, mc, m, n, _initial_covariances(m, sampler), sampler; kwargs...)
end

iterate!(mc::Union{MCMC, MarkovChain}, args...; kwargs...) =
  iterate!(_default_rng(), mc, args...; kwargs...)
