"""
    start!([rng,] fit, chains=1; attempts=5000, distributed=chains>1, progress=true)

Start one-pass fits using the recorded case set, report bounds and a
search over supported dates, parameters and sources. If any search runs
out of attempts, throw `Pathogen.StartExhausted` and leave existing chains
unchanged. Check date bounds and zero rates before retrying. For fixed follow-up
or guided inference from partial observations see `start!` for a fit
constructed with [`EpidemicModel`](@ref).
"""
function start!(rng::AbstractRNG, fit::MCMC{S}, chains::Integer=1;
                attempts::Int=5000, distributed::Bool=chains>1, progress::Bool=true) where S<:DiseaseStateSequence
  chains > 0 || throw(ArgumentError("The number of chains must be positive"))
  attempts > 0 || throw(ArgumentError("The number of attempts must be positive"))
  model = _model_only(fit)
  starts = if chains == 1 && !distributed
    (initialize(rng, MarkovChain, model; attempts=attempts, progress=progress),)
  else
    seeds = [rand(rng, UInt64) for _ in 1:chains]
    _chain_jobs(seeds, distributed, progress, attempts, "Initialization progress") do seed, channel
      initialize(MersenneTwister(seed), MarkovChain, model, channel; attempts=attempts, progress=false)
    end
  end
  # A partial batch would change the number of chains under diagnostics.
  failed = count(mc -> mc === nothing,starts)
  failed == 0 || throw(StartExhausted(
    "No supported start for $failed of $chains chains after $attempts attempts each. " *
    "Check the date bounds, positive rates and possible sources. No chains were added."))
  append!(fit.markov_chains,starts)
  return fit
end

start!(mcmc::MCMC, args...; kwargs...) = start!(_default_rng(), mcmc, args...; kwargs...)
