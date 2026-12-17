function _initial_Σrp(mcmc::MCMC{S, M}) where {
                      S <: DiseaseStateSequence,
                      M <: AbstractILM}
  rp = mcmc.risk_priors
  return Float64[i == j ? var(rp[i]) : 0.0 for i in 1:length(rp), j in 1:length(rp)]/(10 * length(rp))
end

function _initial_Σsm(mcmc::MCMC{S, M}) where {
                      S <: DiseaseStateSequence,
                      M <: PhyloILM}
  smp = mcmc.substitution_model_prior
  return Float64[i == j ? var(smp[i]) : 0.0 for i in 1:length(smp), j in 1:length(smp)]/(10 * length(smp))
end

function Base.convert(::Type{Matrix{Float64}}, sm::AbstractVector{<:NucleicAcidSubstitutionModel})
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

function _adapt!(mc, initial, interval, until, regularization, adapt_risk)
  i = mc.iterations
  (interval == 0 || i > until) && return
  # The initial row is not a sweep. Fitting one row at a time preserves even
  # an incomplete window on return to the caller, without double counting.
  if adapt_risk
    rp = convert(Vector{Float64}, mc.current.parameters.risk)
    isempty(rp) || OnlineStats.fit!(mc.Σrp, rp)
  end
  if mc.Σsm !== nothing && !isempty(initial[2])
    sm = mc.current.parameters.substitution
    OnlineStats.fit!(mc.Σsm, Float64[getproperty(sm, θ) for θ in propertynames(sm)])
  end
  if i % interval == 0 || i == until
    if adapt_risk
      mc.tuning.adapted_Σrp = _adapted_covariance(mc.Σrp, initial[1], mc.adapted_Σrp, regularization)
    end
    if mc.Σsm !== nothing
      mc.tuning.adapted_Σsm = _adapted_covariance(mc.Σsm, initial[2], mc.adapted_Σsm, regularization)
    end
  end
end

function _proposal_covariances(mc, initial, interval)
  rp = interval == 0 || mc.adapted_Σrp === nothing ? initial[1] : mc.adapted_Σrp
  mc.Σsm === nothing && return (rp,)
  sm = interval == 0 || mc.adapted_Σsm === nothing ? initial[2] : mc.adapted_Σsm
  return rp, sm
end

function _run_chain!(rng, mc::MarkovChain{S,M}, mcmc, n, initial, σ;
                     adapt_cov::Int=100, adapt_until::Int=typemax(Int),
                     regularization::Real=1e-6, progress::Bool=true,
                     progress_channel=nothing, risk_update=nothing, save_every::Integer=1, kwargs...) where {S,M}
  save_every >= 0 || throw(ArgumentError("save_every must be nonnegative"))
  if σ isa SIRTimeGibbs && !(mcmc isa MCMC{SIR,<:TNILM})
    throw(ArgumentError("SIRTimeGibbs requires an SIR TN-ILM"))
  end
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
  cache = M == ILM ? nothing : TransmissionRateCache(individuals(mcmc.population))
  work = LikelihoodWorkspace(S, individuals(mcmc.population), M)
  for i in 1:n
    proposal = _proposal_covariances(mc, initial, adapt_cov)
    update!(rng, mc, mcmc, proposal..., σ; transmission_rate_cache=cache,
            likelihood_workspace=work, risk_update=risk_update, save_every=save_every, kwargs...)
    _adapt!(mc, initial, adapt_cov, adapt_until, Float64(regularization), risk_update === nothing)
    meter === nothing || next!(meter)
    progress_channel === nothing || put!(progress_channel, true)
    @logmsg LogLevel(-5000) "MCMC progress" progress=i/n
  end
  return mc
end

# Workers need the model inputs and their own chain. Sending the other chains'
# complete histories on every resume makes a long run needlessly expensive.
_model_only(m::MCMC{<:DiseaseStateSequence}) = typeof(m)(m.problem, similar(m.markov_chains, 0))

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
    chunk = _checkpoint(mc)
    push!(jobs, @spawn try
      _run_chain!(chunk.chain_rng, chunk, model, n, initial, σ;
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
  foreach(_append_chunk!, chains, fetch.(jobs))
  return mcmc
end

function _initial_covariances(m, risk_update=nothing)
  # A custom kernel need not have a Gaussian proposal or a prior with a known variance.
  risk = risk_update === nothing ? _initial_Σrp(m) : zeros(0, 0)
  return m.substitution_model === nothing ? (risk,) : (risk, _initial_Σsm(m))
end

"""
    iterate!([rng,] mcmc, n, σ; event_batches=1, risk_update=nothing, adapt_cov=100,
             adapt_until=typemax(Int), regularization=1e-6, progress=true, save_every=1, ...)

Run `n` additional sweeps. With `save_every=k` retain initialization and
multiples of `k` completed sweeps. With `save_every=0` only advance the
restart state. Adaptation always counts completed sweeps.
The standard deviation `σ` applies to event
times. Pass a risk covariance (and a substitution covariance for PhyloILM)
before `σ` to choose the initial parameter proposals. For SIR TN-ILMs,
pass [`SIRTimeGibbs`](@ref) in place of `σ` to update dates conditionally.

For PhyloILMs, `split_parameters=true` updates the substitution parameters
and then the risk parameters in separate Metropolis steps. Rejection of
one block leaves the other free to move. The default is a joint proposal.
Both options support `DA_couple=true` and `DA_couple=false`.

To replace the risk proposal, pass `risk_update=f`. Once per sweep,
`f(rng, logdensity, current)` receives a fresh conditional log density and
a copy of the current risk vector in natural units (`Vector{Float64}`).
Return a vector in the same order after one transition that preserves
this density. Pathogen includes the risk prior and the probabilities of
any retained parents. It performs no further acceptance test. Use the
supplied RNG. Evaluate `logdensity` serially and only during this call.
This skips risk covariance adaptation. For PhyloILMs pass
`split_parameters=true`. Substitution adaptation still runs.
With [`SIRTimeGibbs`](@ref), ensure all possible pair rates stay finite and
nonnegative throughout the prior support, even for pairs unused in this history.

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
function iterate!(rng::AbstractRNG, mcmc::MCMC, n::Int, σ::Union{Float64,SIRTimeGibbs};
                  risk_update=nothing, kwargs...)
  return _run_chains!(rng, mcmc, n, _initial_covariances(mcmc, risk_update), σ;
                      risk_update=risk_update, kwargs...)
end

function iterate!(rng::AbstractRNG, mc::MarkovChain{S,M}, mcmc::MCMC{S,M},
                  n::Int, σ::Union{Float64,SIRTimeGibbs}; risk_update=nothing, kwargs...) where {S,M}
  return _run_chain!(rng, mc, mcmc, n, _initial_covariances(mcmc, risk_update), σ;
                     risk_update=risk_update, kwargs...)
end

function iterate!(rng::AbstractRNG, mcmc::MCMC{S,M}, n::Int, Σrp::Matrix{Float64},
                  σ::Union{Float64,SIRTimeGibbs}; kwargs...) where {S,M <: _NonSequenceILM}
  return _run_chains!(rng, mcmc, n, (Σrp,), σ; kwargs...)
end

function iterate!(rng::AbstractRNG, mcmc::MCMC{S,M}, n::Int,
                  Σrp::Matrix{Float64}, Σsm::Matrix{Float64}, σ::Float64;
                  condition_on_network::Bool=false, kwargs...) where {S,M <: PhyloILM}
  return _run_chains!(rng, mcmc, n, (Σrp, Σsm), σ; kwargs...)
end

function iterate!(rng::AbstractRNG, mc::MarkovChain{S,M}, mcmc::MCMC{S,M},
                  n::Int, Σrp::Matrix{Float64}, σ::Union{Float64,SIRTimeGibbs},
                  channel::Union{Nothing,RemoteChannel}=nothing; kwargs...) where {S,M <: _NonSequenceILM}
  return _run_chain!(rng, mc, mcmc, n, (Σrp,), σ; progress_channel=channel, kwargs...)
end

function iterate!(rng::AbstractRNG, mc::MarkovChain{S,M}, mcmc::MCMC{S,M},
                  n::Int, Σrp::Matrix{Float64}, Σsm::Matrix{Float64}, σ::Float64,
                  channel::Union{Nothing,RemoteChannel}=nothing; kwargs...) where {S,M <: PhyloILM}
  return _run_chain!(rng, mc, mcmc, n, (Σrp, Σsm), σ; progress_channel=channel, kwargs...)
end

iterate!(mc::Union{MCMC, MarkovChain}, args...; kwargs...) =
  iterate!(_default_rng(), mc, args...; kwargs...)
