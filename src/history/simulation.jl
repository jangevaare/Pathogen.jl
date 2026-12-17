"""
    Simulation(model::EpidemicModel, parameters=NamedTuple())

Construct a simulation without generating any events yet. A conventional
simulation never draws sources. The model and the parameters are retained
for generating observations.
"""
function Simulation(m::EpidemicModel{M}, p=NamedTuple()) where M
  links = M === ILM ? nothing : Transmission[]
  return Simulation{DiseaseGraph,M,typeof(m),typeof(p),Union{Nothing,History},typeof(links),Nothing}(
    m, p, nothing, links, nothing)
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
function _propagate(rng, work, m, p, nmax, person=0, fixed=nothing; fitting=false)
  _reset!(work, m)
  events = Event[]
  start, stop = m.window
  time, period = start, 1
  j = 1
  nextid = 1
  # Preserve the IDs of untouched jumps. A replaced path can reuse IDs.
  reserved = fixed === nothing ? nothing : Set(e.id for e in fixed if e.individual != person)
  # During automatic initialization every path is hidden. A finite model
  # bound applies per person, whereas the simulation safety limit is global.
  counts = fitting && person == 0 && nmax < typemax(Int) ? zeros(Int, length(m.initial)) : nothing
  proposed = 0
  table = person == 0 ? _configure!(work.updates, m) : nothing
  table === nothing || _fill_table!(table, m, p, work, period)
  while time < stop
    while fixed !== nothing && j <= length(fixed) && fixed.events[j].individual == person
      j += 1
    end
    other = fixed === nothing || j > length(fixed) ? Inf : fixed.events[j].time
    change = _next_change(m, period)
    boundary = min(stop, change, other)
    total = table === nothing ? _rates!(work, m, p, period, person) : _table_total(table)
    jump = total == 0 ? Inf : time + randexp(rng) / total
    if jump < boundary
      jump > time || throw(ArgumentError("Jump times are indistinguishable at this precision"))
      if table === nothing
        k = _next_exit(rng, work, total)
        i, edge = work.person[k], m.graph.transitions[work.edge[k]]
      else
        i, k = _draw_table_exit(rng, table, m, p, work.states, period, total)
        edge = m.graph.transitions[k]
      end
      proposed += 1
      if counts !== nothing
        counts[i] += 1
        counts[i] > nmax && return nothing
      elseif proposed > nmax
        fitting && return nothing
        throw(ArgumentError("Exceeded nmax before completing follow-up"))
      end
      while reserved !== nothing && nextid in reserved
        nextid += 1
      end
      push!(events, Event(nextid, i, edge.name, jump))
      if table === nothing
        work.states[i] = edge.to
      else
        _table_jump!(table, m, p, work.states, period, i, edge)
      end
      nextid += 1
      time = jump
    else
      time = boundary
      if change == time
        period += 1
        table === nothing || _fill_table!(table, m, p, work, period)
      end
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
    simulate!([rng,] simulation::Simulation{DiseaseGraph}; nmax=100000, attempts=1000)

Generate a new path for the whole window. Exceeding the jump limit raises
an error and leaves the previous result intact. A stopped simulation with
incomplete follow-up would have a different likelihood. When a TN prior
rules out every source at a jump, retry the whole path up to `attempts`
times. At fixed parameters this conditions on source support.
"""
function simulate!(rng::AbstractRNG, sim::Simulation{DiseaseGraph}; nmax::Integer=100000,
                   attempts::Integer=1000)
  nmax >= 0 || throw(ArgumentError("nmax must be nonnegative"))
  attempts > 0 || throw(ArgumentError("attempts must be positive"))
  m, p = sim.model, sim.parameters
  work = LikelihoodWorkspace(m)
  for attempt in 1:attempts
    h = _propagate(rng, work, m, p, nmax)
    _has_support(m, h, p) || continue
    links = sim.sources === nothing ? nothing : first(_draw_sources(rng, m, h, p))
    sim.history = h
    sim.sources = links
    return sim
  end
  throw(ArgumentError("No history supported by the network prior after $attempts attempts"))
end

"""Model, observation law and data, without simulated histories or parameters."""
struct HistoryObservations{M,L,D}
  model::M
  law::L
  data::D
end

function observe(rng::AbstractRNG, sim::Simulation{DiseaseGraph}, law)
  sim.history === nothing && throw(ArgumentError("Call simulate! before observe"))
  return HistoryObservations(sim.model, law, observe(rng, sim.history, law, sim.parameters))
end

observe(sim::Simulation{DiseaseGraph}, law) = observe(_default_rng(), sim, law)
observe(h::History, law, p=NamedTuple()) = observe(_default_rng(), h, law, p)
