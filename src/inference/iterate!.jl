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
