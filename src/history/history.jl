"""
    Occurrence(id, individual, transition, time)

One jump. The positive `id` is unique within a history and does not encode
the position of the jump in time order.
"""
struct Occurrence
  id::Int
  individual::Int
  transition::Symbol
  time::Float64

  function Occurrence(id::Integer, individual::Integer, transition::Symbol, time::Real)
    id > 0 && individual > 0 || throw(ArgumentError("IDs must be positive"))
    isfinite(Float64(time)) || throw(ArgumentError("Occurrence times must be finite"))
    return new(id, individual, transition, time)
  end
end

function _window(window)
  length(window) == 2 || throw(ArgumentError("Specify the process start and stop"))
  a, b = Float64.(window)
  a < b && isfinite(b - a) ||
    throw(ArgumentError("Expected an increasing window of finite duration"))
  return (a, b)
end

function _initial(g, initial)
  isempty(initial) && throw(ArgumentError("The population is empty"))
  all(s -> haskey(g.outgoing, s), initial) || throw(ArgumentError("Invalid initial state"))
  return collect(Symbol, initial)
end

"""
    History(graph, initial, (start, stop), events=Occurrence[])

A complete path on a fixed roster, conditional on the state at the start.
Events occur in `(start, stop]`. Construction sorts a copy and rejects ties,
unknown IDs and illegal transitions. Treat the stored vectors as read-only.
Use [`retime`](@ref) to move a jump and check its new position.
"""
struct History
  graph::DiseaseGraph
  initial::Vector{Symbol}
  window::Tuple{Float64,Float64}
  events::Vector{Occurrence}

  function History(graph::DiseaseGraph, initial, window, events=Occurrence[])
    start, stop = _window(window)
    states = _initial(graph, initial)
    ordered = sort!(collect(Occurrence, events), by=e -> e.time)
    current = copy(states)
    ids = Set{Int}()
    last = start
    for e in ordered
      e.id in ids && throw(ArgumentError("Duplicate occurrence ID $(e.id)"))
      push!(ids, e.id)
      last < e.time <= stop || throw(ArgumentError("Tied event or time outside (start, stop]"))
      i = e.individual
      i <= length(states) || throw(ArgumentError("Unknown individual $i"))
      haskey(graph.index, e.transition) || throw(ArgumentError("Unknown transition $(e.transition)"))
      edge = transition(graph, e.transition)
      current[i] === edge.from || throw(ArgumentError("Illegal transition $(edge.name) for person $i"))
      current[i] = edge.to
      last = e.time
    end
    return new(graph, states, (start, stop), ordered)
  end
end

individuals(h::History) = length(h.initial)
Base.length(h::History) = length(h.events)
Base.iterate(h::History, args...) = iterate(h.events, args...)
Base.eltype(::Type{History}) = Occurrence
Base.copy(h::History) = History(h.graph, h.initial, h.window, h.events)

"""Iterate over a person's jumps in time order."""
function events_for(h::History, i::Integer)
  checkbounds(h.initial, i)
  return (e for e in h if e.individual == i)
end

"""Iterate over acquisitions during follow-up, optionally for just person `i`."""
acquisitions(h::History) = (e for e in h if transition(h.graph, e.transition).acquisition)
acquisitions(h::History, i::Integer) =
  (e for e in events_for(h, i) if transition(h.graph, e.transition).acquisition)

function _check_time(h, time, side)
  side in (:right, :left) || throw(ArgumentError("Expected :left or :right"))
  h.window[1] <= time <= h.window[2] || throw(ArgumentError("Query outside process window"))
end

"""
    state_at(h, i, time; side=:right)

State after all jumps up to and including `time`. Use `side=:left` for the
state immediately before that time. Both limits at the start equal the
specified initial state.
"""
function state_at(h::History, i::Integer, time::Real; side::Symbol=:right)
  _check_time(h, time, side)
  state = h.initial[i]
  for e in events_for(h, i)
    (e.time > time || (e.time == time && side === :left)) && break
    state = transition(h.graph, e.transition).to
  end
  return state
end

"""Return a new history, moving the occurrence with the given ID."""
function retime(h::History, id::Integer, time::Real)
  index = findfirst(e -> e.id == id, h.events)
  index === nothing && throw(ArgumentError("Unknown occurrence ID $id"))
  events = copy(h.events)
  e = events[index]
  events[index] = Occurrence(id, e.individual, e.transition, time)
  return History(h.graph, h.initial, h.window, events)
end

function Base.show(io::IO, h::History)
  print(io, "History with ", individuals(h), " individuals and ", length(h),
        " jumps over (", h.window[1], ", ", h.window[2], "]")
end

"""Counts for every declared state at a time, including unoccupied states."""
function state_counts(h::History, time::Real; side::Symbol=:right)
  _check_time(h, time, side)
  counts = Dict(s => 0 for s in h.graph.states)
  for state in h.initial
    counts[state] += 1
  end
  for e in h
    (e.time > time || (side === :left && e.time == time)) && break
    edge = transition(h.graph, e.transition)
    counts[edge.from] -= 1
    counts[edge.to] += 1
  end
  return counts
end

function Base.summary(h::History; time=h.window[2])
  counts = state_counts(h, time)
  return DataFrame(state=h.graph.states, count=[counts[s] for s in h.graph.states])
end
