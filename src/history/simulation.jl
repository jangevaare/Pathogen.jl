"""
    Simulation(model::EpidemicModel, parameters=NamedTuple())

Construct a simulation without generating any events yet. A conventional
simulation never draws sources. The model and the parameters are retained
for generating observations.
"""
function Simulation(m::EpidemicModel{M}, p=NamedTuple()) where M
  links = M === ILM ? nothing : Transmission[]
  return Simulation{M,typeof(m),typeof(p),Union{Nothing,History},typeof(links)}(
    m, EpidemicState{Union{Nothing,History},typeof(links),typeof(p)}(nothing, links, p))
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

# Sample a marked jump before the next fixed change in risk.
function _arrival(rng, events::Vector{Event}, work, table, m, p, time, boundary, period, person, id)
  total = table === nothing ? _rates!(work, m, p, period, person) : _table_total(table)
  total > 0 || return nothing
  jump = time + randexp(rng) / total
  # Scheduled hazards change before a coincident jump. Fixed jumps of
  # another person also take precedence over a proposed event here.
  jump < boundary || (jump == boundary == m.window[2] && person == 0) || return nothing
  if table === nothing
    slot = _next_exit(rng, work, total)
    i, k = work.person[slot], work.edge[slot]
  else
    i, k = _draw_table_exit(rng, table, m, p, work.states, period, total)
  end
  return Event(id, i, m.graph.transitions[k].name, jump), nothing
end

_record_jump!(events::Vector{Event}, event, link) = push!(events, event)

# The stopping rule belongs to the caller. Forward proposals replace
# only the chosen person's jumps. Other jumps are fixed changes to that
# person's environment. Simulation from a prefix keeps the original IDs.
function _run_process!(rng, output, work, table, m, p, time, stop, nmax;
                       person=0, fixed=nothing, fitting=false, guide=nothing)
  period = 1 + count(t -> t <= time, m.changes)
  if table !== nothing
    _fill_table!(table, m, p, work, period; sampling=true)
  end
  fixed isa History && (fixed = fixed.events)
  reserved = if fixed !== nothing
    Set(e.id for e in fixed if e.individual != person)
  elseif !isempty(output)
    Set(e.id for e in output)
  else
    nothing
  end
  counts = fitting && person == 0 && nmax < typemax(Int) ? zeros(Int, length(m.initial)) : nothing
  proposed = length(output)
  nextid, j = 1, 1
  while time < stop
    while fixed !== nothing && j <= length(fixed) && fixed[j].individual == person
      j += 1
    end
    other = fixed === nothing || j > length(fixed) ? Inf : fixed[j].time
    change = _next_change(m, period)
    boundary = min(stop, change, other)
    while reserved !== nothing && nextid in reserved
      nextid += 1
    end
    arrival = guide === nothing ?
      _arrival(rng, output, work, table, m, p, time, boundary, period, person, nextid) :
      _free_arrival(rng, guide, work, m, p, time, boundary, period, nextid)
    if arrival === nothing
      isfinite(boundary) || break
      time = boundary
      if change == time
        period += 1
        table === nothing || _fill_table!(table, m, p, work, period; sampling=true)
      end
      if other == time
        e = fixed[j]
        guide === nothing || _scheduled_jump!(guide,m,work.states,e) || return nothing
        person == 0 && push!(output, e)
        work.states[e.individual] = transition(m.graph, e.transition).to
        j += 1
      end
      continue
    end
    event, link = arrival
    event.time > time || throw(ArgumentError("Jump times are indistinguishable at this precision"))
    i, edge = event.individual, transition(m.graph, event.transition)
    proposed += 1
    if counts !== nothing
      counts[i] += 1
      counts[i] > nmax && return nothing
    elseif proposed > nmax
      fitting && return nothing
      throw(ArgumentError("Exceeded nmax before completing follow-up"))
    end
    if table === nothing
      work.states[i] = edge.to
    else
      _table_jump!(table, m, p, work.states, period, i, edge)
    end
    _record_jump!(output, event, link)
    nextid += 1
    time = event.time
  end
  return output
end

function _propagate(rng, work, m, p, nmax, person=0, fixed=nothing; fitting=false, prefix=nothing)
  _reset!(work, m)
  events = prefix === nothing ? Event[] : copy(prefix.events)
  for e in events
    work.states[e.individual] = transition(m.graph, e.transition).to
  end
  time = prefix === nothing ? m.window[1] : prefix.window[2]
  table = person == 0 ? _configure!(work.updates, m) : nothing
  output = _run_process!(rng, events, work, table, m, p, time, m.window[2], nmax;
                         person=person, fixed=fixed, fitting=fitting)
  output === nothing && return nothing
  person == 0 && return History(m.graph, m.initial, m.window, events)
  return _replace_path(fixed, ReplacePath(person, events))
end

function _prefix!(work, m::EpidemicModel{M}, p, from, nmax) where M
  from === nothing && return nothing
  from isa Simulation{M} && from.history !== nothing ||
    throw(ArgumentError("Supply a completed simulation of the same model family"))
  h = from.history
  _check_history(m, h; prefix=true)
  length(h) <= nmax || throw(ArgumentError("The prefix exceeds nmax"))
  isfinite(_path_logdensity!(work, m, h, p; conditioning=:fixed)) ||
    throw(ArgumentError("The prefix is not supported by these rates"))
  if M !== ILM && !isfinite(_source_score(m, h, p, from.sources))
    throw(ArgumentError("The supplied sources are not supported in the extended model"))
  end
  return h
end

"""
    simulate!([rng,] simulation::Simulation; nmax=100000, attempts=1000, from=nothing)

Generate a new path for the whole window. Exceeding the jump limit raises
an error and leaves the previous result intact. A stopped simulation with
incomplete follow-up would have a different likelihood. When a TN prior
rules out every source at a jump, retry the whole path up to `attempts`
times. At fixed parameters this conditions on source support.

Between scheduled rate changes, [Gillespie's direct method (1976)](https://www.sciencedirect.com/science/article/pii/0021999176900413)
draws an exponential waiting time at the total rate and chooses a jump
in proportion to its rate. If a rate change comes first, draw again
using the new rates.

To extend follow-up, construct a model with the same entry conditions
and a later endpoint, then supply the previous simulation as `from`.
The earlier history and sources stay fixed. Only the continuation is
drawn, conditional on that prefix, and `nmax` counts all events.
"""
function simulate!(rng::AbstractRNG, sim::Simulation; nmax::Integer=100000,
                   attempts::Integer=1000, from=nothing)
  nmax >= 0 || throw(ArgumentError("nmax must be nonnegative"))
  attempts > 0 || throw(ArgumentError("attempts must be positive"))
  m, p = _with_rate_cache(sim.model), sim.parameters
  _formula_support(m,p) || throw(DomainError(p,"Rate variables must be finite and nonnegative"))
  work = LikelihoodWorkspace(m)
  prefix = _prefix!(work, m, p, from, nmax)
  retained = from === nothing ? nothing : from.sources
  for attempt in 1:attempts
    h = _propagate(rng, work, m, p, nmax; prefix=prefix)
    _has_support(m, h, p) || continue
    links = sim.sources === nothing ? nothing : first(_draw_sources(rng, m, h, p, retained))
    sim.state = typeof(sim.state)(h, links, p)
    return sim
  end
  throw(ArgumentError("No history supported by the network prior after $attempts attempts"))
end

"""
    HistoryObservations(model, data)
    HistoryObservations(model, law, data)

Bind observed records to a fixed-window model. The two-argument form
uses the observation law declared in `model`. The three-argument form
sets the law for these records. Both keep the model family when passed
to `MCMC`. Simulated histories and parameter draws stay out of the data.
"""
struct HistoryObservations{M,D}
  model::M
  data::D
end
HistoryObservations(m,law,data) =
  HistoryObservations(_model_with(_with_alignment(m,nothing);observations=law),data)

function Base.getproperty(o::HistoryObservations,key::Symbol)
  key === :law && return o.model.observations
  return getfield(o,key)
end
Base.propertynames(::HistoryObservations,private::Bool=false) = (:model,:law,:data)

"""
    observe([rng,] sim[, law])

Generate surveillance records from a completed fixed-window simulation.
Omit `law` to use the observation mechanism declared in the model.
The returned [`HistoryObservations`](@ref) keeps the records and the
law used to generate them. For sequence data, provide a sample table
and a sequence length.
"""
function observe(rng::AbstractRNG, sim::Simulation, law)
  sim.history === nothing && throw(ArgumentError("Call simulate! before observe"))
  return HistoryObservations(sim.model, law, observe(rng, sim.history, law, sim.parameters))
end

function observe(rng::AbstractRNG, sim::Simulation)
  law = sim.model.observations
  law === nothing && throw(ArgumentError("Supply an observation law to the model or to observe"))
  return observe(rng, sim, law)
end
observe(sim::Simulation, args...) = observe(_default_rng(), sim, args...)
observe(h::History, law, p=NamedTuple()) = observe(_default_rng(), h, law, p)

simulate!(sim::Simulation; kwargs...) = simulate!(_default_rng(), sim; kwargs...)
"""
    InferenceProblem(records; fixed_paths=nothing, constraints=[], parameters=(;), priors=(;), ...)
    InferenceProblem(model; data=nothing, ...)

Bind the evidence and parameters of one study before starting any chains.
Use `fixed_paths=Dict(2 => [Event(2, :S => :I, 1.5)])` to specify the
complete history of person 2. An empty list means the person had no jumps.
Use `fixed_paths=history` when all paths are known. People omitted from
the dictionary can have unobserved episodes. For partial information use
[`EventWindow`](@ref), [`EventOccurrence`](@ref), [`DurationConstraint`](@ref)
or [`UnorderedCaseDates`](@ref). Fixed parameters have no entry in `priors`.

With `conditioning=:first_event` the set of events must be known before
fitting. Bind [`CaseReports`](@ref) with a complete roster or supply
`event_roster=history`. The latter specifies each person's transitions
in order. Dates on uncertain paths remain free within the stated bounds.
"""
InferenceProblem(records::HistoryObservations; kwargs...) =
  InferenceProblem(records.model, records.law, records.data; kwargs...)
InferenceProblem(model::EpidemicModel, law=model.observations; data=nothing, kwargs...) =
  InferenceProblem(model, law, data; kwargs...)
MCMC(problem::InferenceProblem) = _graph_fit(problem)
