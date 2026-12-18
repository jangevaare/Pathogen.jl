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
  m = _course_process(sim.event_rates, sim.risk_functions, sim.population,
                      sim.disease_states, sim.transmission_rates)
  work = (states=sim.disease_states,)
  return _run_process!(rng, sim, work, sim.event_rates.table, m, sim.parameters, sim.time,
                       tmax, nmax; deadline=time() + pmax)
end

simulate!(sim::Simulation; kwargs...) = simulate!(_default_rng(), sim; kwargs...)
