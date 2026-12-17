"""
    simulate!([rng,] sim::Simulation; tmax=Inf, nmax=100000, pmax=Inf)

Advance a compact one-pass simulation up to an absolute time, a cumulative
jump count or a processing limit in seconds. A jump at `tmax` is included.
If the hazard is zero, stop and advance the clock to a finite `tmax`.
Calling again with a larger limit continues from the current state.
These stopping rules do not define the follow-up of a one-pass likelihood.
"""
function simulate!(rng::AbstractRNG,
                   sim::Simulation{T};
                   tmax::Float64=Inf,
                   nmax::Int64=100000,
                   pmax::Float64=Inf) where T <: DiseaseStateSequence
  tmax >= sim.time || throw(ArgumentError("tmax cannot precede the current time"))
  nmax >= 0 || throw(ArgumentError("nmax must be nonnegative"))
  pmax > 0 || throw(ArgumentError("pmax must be positive"))
  (tmax == sim.time || sim.iterations >= nmax) && return sim
  stoptime = time() + pmax
  while true
    # Generate the new event and associated specific transmission when applicable
    event = generate(rng, Event, sim.event_rates, sim.time)
    if event === nothing
      # There is no later change in the time-homogeneous one-pass model.
      isfinite(tmax) && (sim.course.time = tmax)
      break
    end
    transmission = sim.transmission_rates === nothing ? nothing :
      generate(rng, Transmission, sim.transmission_rates, event, T)
    if event.time > tmax
      sim.course.time = tmax
      @debug "Simulation stopped: simulation time maximum reached"
      break
    else
      update!(sim, event, transmission)
    end
    if sim.iterations >= nmax
      @debug "Simulation stopped: iteration maximum reached"
      break
    elseif pmax < Inf && time() >= stoptime
      @debug "Simulation stopped: processing time maximum reached"
      break
    end
  end
  return sim
end

simulate!(sim::Simulation; kwargs...) = simulate!(_default_rng(), sim; kwargs...)
