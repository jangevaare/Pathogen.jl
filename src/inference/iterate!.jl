# A prior can have a well-defined scale and no finite second moment.
# For such priors match the middle half of a Gaussian proposal to the
# middle half of the prior. This changes only the proposal, never the prior.
function _proposal_variance(d)
  v = try
    Float64(var(d))
  catch err
    err isa MethodError || rethrow()
    NaN
  end
  0 < v < Inf && return v
  middle = try
    quantile(d,0.75) - quantile(d,0.25)
  catch err
    err isa MethodError || rethrow()
    NaN
  end
  v = (Float64(middle)/1.3489795003921634)^2
  0 < v < Inf && return v
  throw(ArgumentError("Specify a finite proposal covariance for this prior"))
end

function _fixed_gaussian_prior(d, i, block)
  d isa DiscreteUnivariateDistribution || return false
  _point_prior(d) && return true
  remedy = block === :risk ? "Supply a risk_update for discrete risk parameters." :
           "Discrete substitution rates with multiple values require importance sampling with sweeps=0."
  throw(ArgumentError("Gaussian proposals require a continuous or singleton discrete prior " *
                      "for $block parameter $i. " * remedy))
end

function _prior_covariance(priors, n, block)
  variances = Float64[_fixed_gaussian_prior(priors[i],i,block) ? 0.0 :
                      _proposal_variance(priors[i]) for i in 1:n]
  free = count(x -> !iszero(x), variances)
  free == 0 && return zeros(n,n)
  scaled = variances ./ (10 * free)
  all(i -> iszero(variances[i]) || scaled[i] > 0,1:n) ||
    throw(ArgumentError("Specify a finite proposal covariance for the $block parameters"))
  return Matrix(Diagonal(scaled))
end

function _initial_Σrp(mcmc::MCMC{S, M}) where {
                      S <: DiseaseStateSequence,
                      M <: AbstractILM}
  rp = mcmc.risk_priors
  return _prior_covariance(rp,length(rp),:risk)
end

function _initial_Σsm(mcmc::MCMC{S, M}) where {
                      S <: DiseaseStateSequence,
                      M <: PhyloILM}
  smp = mcmc.substitution_model_prior
  n = _substitution_rate_count(mcmc.substitution_model, length(smp))
  return _prior_covariance(smp,n,:substitution)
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
  OnlineStats.nobs(moments) < 2 && return fallback
  free = _free_covariance_indices(initial)
  isempty(free) && return fallback
  empirical = value(moments)
  # With no observed variation, keep a usable scale and try again later.
  any(i -> empirical[i, i] > eps(Float64) * initial[i, i], free) || return fallback
  fixed = length(free) < size(initial,1)
  estimate = fixed ? empirical[free,free] : empirical
  baseline = fixed ? initial[free,free] : initial
  proposal = estimate * (2.38^2 / length(free)) + regularization * baseline
  all(isfinite,proposal) && isposdef(proposal) || return fallback
  fixed || return proposal
  covariance = zeros(size(initial))
  covariance[free,free] = proposal
  return covariance
end

function _adapt!(mc, initial, refresh, regularization, adapt_risk)
  # The initial row is not a sweep. Fitting one row at a time preserves even
  # an incomplete window on return to the caller, without double counting.
  if adapt_risk
    rp = convert(Vector{Float64}, mc.current.parameters.risk)
    isempty(rp) || OnlineStats.fit!(mc.Σrp, rp)
  end
  if mc.Σsm !== nothing && !isempty(initial[2])
    sm = mc.current.parameters.substitution
    # Fixed equilibrium frequencies never enter the rate proposal.
    names = propertynames(sm)
    OnlineStats.fit!(mc.Σsm, Float64[getproperty(sm, names[j]) for j in axes(initial[2],1)])
  end
  if refresh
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

function _compatible_covariance(adapted, initial)
  adapted === nothing && return nothing
  size(adapted) == size(initial) || return nothing
  all(i -> iszero(adapted[i,i]) == iszero(initial[i,i]),axes(initial,1)) || return nothing
  return adapted
end

# Chain-local scratch is created on the worker. Jobs never close over a
# fitted model containing other chains or their accumulated draws.
function _chain_jobs(run, jobs, distributed, progress, steps, description)
  schedule = distributed ? pmap : map
  progress || return schedule(job -> run(job, nothing), jobs)
  meter = Progress(steps * length(jobs); desc=description)
  channel = RemoteChannel(() -> Channel{Bool}(32), myid())
  reader = @async begin
    while take!(channel)
      next!(meter)
    end
  end
  try
    return schedule(job -> run(job, channel), jobs)
  finally
    # The caller also closes the progress display if a worker fails
    # before it has started the first transition.
    put!(channel, false)
    wait(reader)
    close(channel)
    finish!(meter)
  end
end

_run_recorded!(run, stream, mc, show, channel, ::Nothing) =
  run(stream, mc, show, channel, nothing)

function _advance_chains!(run, rng, fit, n, distributed, progress, recorder)
  chains = fit.markov_chains
  isempty(chains) && throw(ArgumentError("Call start! before iterate!"))
  n >= 0 || throw(ArgumentError("The number of sweeps must be nonnegative"))
  n == 0 && return fit
  # Stage recorded chunks even in serial runs. A numerical answer can
  # fail after earlier sweeps have completed. Install the new state and
  # counters only after all requested answers have been computed.
  jobs = distributed || recorder !== nothing ? _checkpoint.(chains) : chains
  if length(chains) == 1 && !distributed
    mc = first(jobs)
    stream = rng === nothing ? mc.chain_rng : rng
    result = _run_recorded!(run,stream,mc,progress,nothing,recorder)
    recorder === nothing && return fit
    _append_chunk!(first(chains),mc)
    return [last(result)]
  end
  for mc in jobs
    if mc.chain_rng === nothing
      mc.chain_rng = MersenneTwister(rand(rng, UInt64))
    end
  end
  chunks = _chain_jobs(jobs, distributed, progress, n, "MCMC progress") do mc, channel
    _run_recorded!(run, mc.chain_rng, mc, false, channel, recorder)
  end
  if recorder !== nothing
    foreach(_append_chunk!, chains, first.(chunks))
    return last.(chunks)
  end
  distributed && foreach(_append_chunk!, chains, chunks)
  return fit
end

# A transition returns a complete supported draw. Only the outer loop
# records it and advances the absolute clock for adaptation and thinning.
function _sweeps!(transition, adapt, mc, n, save_every, interval, until, progress, channel)
  meter = progress && channel === nothing ? Progress(n; desc="MCMC progress") : nothing
  for i in 1:n
    _advance!(mc, transition(), save_every)
    if interval > 0 && mc.iterations <= until
      adapt(mc.iterations % interval == 0 || mc.iterations == until)
    end
    meter === nothing || next!(meter)
    channel === nothing || put!(channel, true)
    @logmsg LogLevel(-5000) "MCMC progress" progress=i/n
  end
  return mc
end

function _run_chain!(rng, mc::MarkovChain{S,M}, mcmc, n, initial, σ,
                     target::GeneticTarget=GeneticTarget();
                     adapt_cov::Int=100, adapt_until::Int=typemax(Int),
                     regularization::Real=1e-6, progress::Bool=true,
                     progress_channel=nothing, risk_update=nothing, save_every::Integer=1,
                     extra_moves=(), monitor=nothing, kwargs...) where {S,M}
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
  _check_continuation(mc,mcmc.problem)
  cache = M == ILM ? nothing : TransmissionRateCache(individuals(mcmc.population))
  work = LikelihoodWorkspace(S, individuals(mcmc.population), M)
  schedule = _course_schedule(mcmc, mc, extra_moves, target)
  # Checkpoints from earlier versions can store a covariance that moved
  # all coordinates, even when some of their priors were point masses.
  if adapt_cov > 0
    if risk_update === nothing
      mc.tuning.adapted_Σrp = _compatible_covariance(mc.adapted_Σrp,initial[1])
    end
    if mc.Σsm !== nothing
      mc.tuning.adapted_Σsm = _compatible_covariance(mc.adapted_Σsm,initial[2])
    end
  end
  weights = M === PhyloILM ? (target,) : ()
  function transition()
    proposal = _proposal_covariances(mc, initial, adapt_cov)
    state = _course_transition(rng, mc, mcmc, proposal..., σ, weights...; transmission_rate_cache=cache,
                               likelihood_workspace=work, risk_update=risk_update, kwargs...)
    result = _apply_course_moves(rng, mc, state, schedule)
    monitor === nothing || monitor(first(result))
    return result
  end
  adapt(refresh) = _adapt!(mc, initial, refresh, Float64(regularization), risk_update === nothing)
  return _sweeps!(transition, adapt, mc, n, save_every, adapt_cov, adapt_until, progress, progress_channel)
end

_model_only(m::MCMC{<:DiseaseStateSequence}) = _empty_fit(m)

function _run_chains!(rng, mcmc, n, initial, σ; progress::Bool=true,
                      distributed::Bool=length(mcmc.markov_chains)>1, _recorder=nothing,
                      save_every::Integer=1, adapt_cov::Int=100, adapt_until::Int=typemax(Int),
                      regularization::Real=1.e-6, kwargs...)
  sweep = _case_schedule(σ,initial,false;kwargs...)
  return _run_scheduled!(rng,mcmc,n,sweep;progress=progress,distributed=distributed,
                         _recorder=_recorder,save_every=save_every,adapt_cov=adapt_cov,
                         adapt_until=adapt_until,regularization=regularization)
end

"""
    iterate!([rng,] mcmc, n, σ; event_batches=1, risk_update=nothing, adapt_cov=100,
             adapt_until=typemax(Int), regularization=1e-6, progress=true, save_every=1, extra_moves=(), ...)

Run `n` additional sweeps. With `save_every=k` retain initialization and
multiples of `k` completed sweeps. With `save_every=0` only advance the
restart state. Adaptation always counts completed sweeps.
The standard deviation `σ` applies to event
times. Pass a risk covariance (and a substitution covariance for PhyloILM)
before `σ` to choose the initial parameter proposals. For SIR TN-ILMs,
pass [`SIRTimeGibbs`](@ref) in place of `σ` to update dates conditionally.
Keep singleton discrete priors at their fixed values with zero covariance
rows and columns. Gaussian proposals need positive variance for every
varying coordinate. For discrete risks with more than one possible value,
use `risk_update`.

For distinct dates with finite report bounds, `extra_moves` runs a tuple
of graph date and transmission moves after the standard one-pass transition,
before recording the state. For instance, pass `event_batches=0` and
`extra_moves=(EventTimeGibbs(), LinkedShift(1.0))` to use those date moves
in a TNILM. Case status and the observation law remain fixed. For exact
ties, including zero latency, use the original batch proposals. At zero
latency, each linked exposure and onset counts as one date when creating
the shuffled batches.

For PhyloILMs, `split_parameters=true` updates the substitution parameters
and then the risk parameters in separate Metropolis steps. Rejection of
one block leaves the other free to move. The default is a joint proposal.
With `DA_couple=false`, a separate step proposes a new source for one
random acquisition. With `DA_couple=true`, a batch proposes sources for
the acquisitions whose dates it updates. Setting `event_batches=0` in
this mode keeps both dates and links fixed during the standard sweep.
In either mode, `extra_moves` can update dates and links afterwards.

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

Each chain has a private stream from initialization. A supplied RNG
overrides it for one serial chain. In that case keep using the same
advancing RNG for continuation. The default distributes multiple one-pass chains to Julia
workers. Set `distributed=false` to run them in order on this process.
Use the same settings on both sides of a restart.
"""
function iterate!(rng::Union{Nothing,AbstractRNG}, mcmc::MCMC, n::Int, σ::Union{Float64,SIRTimeGibbs};
                  risk_update=nothing, kwargs...)
  return _run_chains!(rng, mcmc, n, (), σ;
                      risk_update=risk_update, kwargs...)
end

function iterate!(rng::AbstractRNG, mc::MarkovChain{S,M}, mcmc::MCMC{S,M},
                  n::Int, σ::Union{Float64,SIRTimeGibbs}; risk_update=nothing, kwargs...) where {S,M}
  return _run_chain!(rng, mc, mcmc, n, _case_matrices(mcmc, (), risk_update), σ;
                     risk_update=risk_update, kwargs...)
end

function iterate!(rng::Union{Nothing,AbstractRNG}, mcmc::MCMC{S,M}, n::Int, Σrp::Matrix{Float64},
                  σ::Union{Float64,SIRTimeGibbs}; kwargs...) where {S,M <: _NonSequenceILM}
  return _run_chains!(rng, mcmc, n, (Σrp,), σ; kwargs...)
end

function iterate!(rng::Union{Nothing,AbstractRNG}, mcmc::MCMC{S,M}, n::Int,
                  Σrp::Matrix{Float64}, Σsm::Matrix{Float64}, σ::Float64;
                  condition_on_network::Bool=false, kwargs...) where {S,M <: PhyloILM}
  return _run_chains!(rng, mcmc, n, (Σrp, Σsm), σ; kwargs...)
end

function iterate!(rng::AbstractRNG, mc::MarkovChain{S,M}, mcmc::MCMC{S,M},
                  n::Int, Σrp::Matrix{Float64}, σ::Union{Float64,SIRTimeGibbs},
                  channel::Union{Nothing,RemoteChannel}=nothing; risk_update=nothing,
                  kwargs...) where {S,M <: _NonSequenceILM}
  initial = _case_matrices(mcmc,(Σrp,),risk_update)
  return _run_chain!(rng, mc, mcmc, n, initial, σ;
                     progress_channel=channel,risk_update=risk_update,kwargs...)
end

function iterate!(rng::AbstractRNG, mc::MarkovChain{S,M}, mcmc::MCMC{S,M},
                  n::Int, Σrp::Matrix{Float64}, Σsm::Matrix{Float64}, σ::Float64,
                  channel::Union{Nothing,RemoteChannel}=nothing; risk_update=nothing,
                  kwargs...) where {S,M <: PhyloILM}
  initial = _case_matrices(mcmc,(Σrp,Σsm),risk_update)
  return _run_chain!(rng, mc, mcmc, n, initial, σ;
                     progress_channel=channel,risk_update=risk_update,kwargs...)
end

iterate!(fit::MCMC{<:DiseaseStateSequence}, args...; kwargs...) =
  iterate!(nothing, fit, args...; kwargs...)
iterate!(mc::MarkovChain, args...; kwargs...) =
  iterate!(mc.chain_rng === nothing ? _default_rng() : mc.chain_rng, mc, args...; kwargs...)
