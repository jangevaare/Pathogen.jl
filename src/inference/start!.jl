"""
    start!([rng,] fit, chains=1; attempts=5000, distributed=chains>1, progress=true)

Start one-pass fits using the recorded case set, report bounds and a
search over supported dates, parameters and sources. For fixed follow-up
or guided inference from partial observations see `start!` for a fit
constructed with [`EpidemicModel`](@ref).
"""
function start!(rng::AbstractRNG, fit::MCMC{S}, chains::Integer=1;
                attempts::Int=5000, distributed::Bool=chains>1, progress::Bool=true) where S<:DiseaseStateSequence
  chains > 0 || throw(ArgumentError("The number of chains must be positive"))
  model = _model_only(fit)
  if chains == 1 && !distributed
    mc = initialize(rng, MarkovChain, model; attempts=attempts, progress=progress)
    mc === nothing || push!(fit.markov_chains, mc)
    return fit
  end
  seeds = [rand(rng, UInt64) for _ in 1:chains]
  starts = _chain_jobs(seeds, distributed, progress, attempts, "Initialization progress") do seed, channel
    initialize(MersenneTwister(seed), MarkovChain, model, channel; attempts=attempts, progress=false)
  end
  for mc in starts
    mc === nothing || push!(fit.markov_chains, mc)
  end
  return fit
end

start!(mcmc::MCMC, args...; kwargs...) = start!(_default_rng(), mcmc, args...; kwargs...)
