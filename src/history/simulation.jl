"""A fixed-window simulation. Call `simulate!` to generate its complete history."""
mutable struct HistorySimulation{M,P,L}
  model::M
  parameters::P
  history::Union{Nothing,History}
  sources::L
end

"""
    Simulation(model::EpidemicModel, parameters=NamedTuple())

Construct a simulation without generating any events yet. A conventional
simulation never draws sources. The model and the parameters are retained
for generating observations.
"""
function Simulation(m::EpidemicModel{M}, p=NamedTuple()) where M
  links = M == TNILM ? EpisodeLink[] : nothing
  return HistorySimulation{typeof(m),typeof(p),typeof(links)}(m, p, nothing, links)
end

# Exponential competition, restarting only at an actual change of hazard.
# A zero rate skips ahead to the next scheduled change or the end.
function _next_exit(rng, work, total)
  u = rand(rng) * total
  for k in eachindex(work.rates)
    u -= work.rates[k]
    u < 0 && return k
  end
  return lastindex(work.rates)
end

# With person > 0, keep all other paths fixed, changing the environment at
# their jump times. This is also the proposal whose log density is evaluated
# by _path_logdensity! for a whole-person replacement.
function _propagate(rng, work, m, p, nmax, person=0, fixed=nothing)
  _reset!(work, m)
  events = Occurrence[]
  start, stop = m.window
  time, period = start, 1
  j = 1
  nextid = 1
  if fixed !== nothing
    for e in fixed
      nextid = max(nextid, e.id + 1)
    end
  end
  proposed = 0
  while time < stop
    while fixed !== nothing && j <= length(fixed) && fixed.events[j].individual == person
      j += 1
    end
    other = fixed === nothing || j > length(fixed) ? Inf : fixed.events[j].time
    change = _next_change(m, period)
    boundary = min(stop, change, other)
    total = _rates!(work, m, p, period, person)
    jump = total == 0 ? Inf : time + randexp(rng) / total
    if jump < boundary
      jump > time || throw(ArgumentError("Jump times are indistinguishable at this precision"))
      proposed += 1
      proposed > nmax && throw(ArgumentError("Exceeded nmax before completing follow-up"))
      k = _next_exit(rng, work, total)
      i, edge = work.person[k], m.graph.transitions[work.edge[k]]
      push!(events, Occurrence(nextid, i, edge.name, jump))
      work.states[i] = edge.to
      nextid += 1
      time = jump
    else
      time = boundary
      change == time && (period += 1)
      if other == time
        e = fixed.events[j]
        push!(events, e)
        work.states[e.individual] = transition(m.graph, e.transition).to
        j += 1
      end
    end
  end
  return History(m.graph, m.initial, m.window, events)
end

"""
    simulate!([rng,] simulation::HistorySimulation; nmax=100000)

Generate a new path for the whole window. Exceeding the jump limit raises
an error and leaves the previous result intact. A stopped simulation with
incomplete follow-up would have a different likelihood.
"""
function simulate!(rng::AbstractRNG, sim::HistorySimulation; nmax::Integer=100000)
  nmax >= 0 || throw(ArgumentError("nmax must be nonnegative"))
  m, p = sim.model, sim.parameters
  h = _propagate(rng, HistoryWorkspace(m), m, p, nmax)
  links = sim.sources === nothing ? nothing : sample_sources(rng, m, h, p)
  sim.history = h
  sim.sources = links
  return sim
end
simulate!(sim::HistorySimulation; kwargs...) = simulate!(_default_rng(), sim; kwargs...)

"""Model, observation law and data, without simulated histories or parameters."""
struct HistoryObservations{M,L,D}
  model::M
  law::L
  data::D
end

function observe(rng::AbstractRNG, sim::HistorySimulation, law)
  sim.history === nothing && throw(ArgumentError("Call simulate! before observe"))
  return HistoryObservations(sim.model, law, observe(rng, sim.history, law, sim.parameters))
end

observe(sim::HistorySimulation, law) = observe(_default_rng(), sim, law)
observe(h::History, law, p=NamedTuple()) = observe(_default_rng(), h, law, p)
