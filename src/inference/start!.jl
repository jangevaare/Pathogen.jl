function start!(rng::AbstractRNG, mcmc::MCMC, n_chains::Int=1;
                attempts::Int=5000, progress::Bool=true)
  n_chains > 0 || throw(ArgumentError("Start at least one chain"))
  if n_chains == 1
    mc = initialize(rng, MarkovChain, mcmc; attempts=attempts, progress=progress)
    mc === nothing || push!(mcmc.markov_chains, mc)
    return mcmc
  end
  model = _model_only(mcmc)
  channel = progress ? RemoteChannel(()->Channel{Bool}(10), myid()) : nothing
  jobs = Future[]
  for i in 1:n_chains
    chain_rng = MersenneTwister(rand(rng, UInt64))
    push!(jobs, @spawn try
      initialize(chain_rng, MarkovChain, model, channel; attempts=attempts, progress=false)
    finally
      channel === nothing || put!(channel, false)
    end)
  end
  if progress
    meter = Progress(n_chains * attempts; desc="Initialization progress")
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
  for job in jobs
    mc = fetch(job)
    mc === nothing || push!(mcmc.markov_chains, mc)
  end
  return mcmc
end

start!(mcmc::MCMC, args...; kwargs...) = start!(_default_rng(), mcmc, args...; kwargs...)
