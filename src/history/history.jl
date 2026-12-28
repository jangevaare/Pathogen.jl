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
    History(graph, initial, (start, stop), events=Event[])

A complete path on a fixed roster, conditional on the state at the start.
Events occur in `(start, stop]`. Construction sorts a copy and rejects ties,
duplicate IDs and illegal transitions. The one-pass conversion can request
`ties=:course` to process simultaneous events by transition column and then
roster order. Tie ordering has no effect on the follow-up window. A one-pass
conversion with no supplied window stores only the span of the events.
Treat the stored vectors as read-only.
Use [`retime`](@ref) to move a jump and check its new position.
"""
struct History
  graph::DiseaseGraph
  initial::Vector{Symbol}
  window::Tuple{Float64,Float64}
  events::Vector{Event}
  ties::Symbol
  inferred_window::Bool
  offsets::Vector{Int}
  order::Vector{Int}

  function History(graph::DiseaseGraph, initial, window, events=Event[];
                   ties::Symbol=:reject, inferred_window::Bool=false)
    start, stop = _window(window)
    states = _initial(graph, initial)
    ties in (:reject, :course) || throw(ArgumentError("Expected :reject or :course for ties"))
    ordered = collect(Event, events)
    # Preserve any IDs that already identify links, then fill gaps for
    # events supplied without IDs. Resolve state pairs once at binding.
    if any(e -> e.id == 0 || !(e.transition isa Symbol), ordered)
      reserved = Set(e.id for e in ordered if e.id > 0)
      next_id = 1
      for (k, event) in enumerate(ordered)
        id = event.id
        if id == 0
          while next_id in reserved
            next_id += 1
          end
          id = next_id
          next_id += 1
        end
        name = _edge_name(graph, event.transition)
        ordered[k] = Event(id, event.individual, name, event.time)
      end
    end
    if ties === :course
      sort!(ordered, by=e -> (e.time, get(graph.index, e.transition, 0), e.individual))
    else
      sort!(ordered, by=e -> e.time)
    end
    current = copy(states)
    # Index each person's chronological events without storing a second
    # set of dates, or allocating an array for every person.
    offsets = zeros(Int, length(states)+1)
    ids = Set{Int}()
    last = start
    for e in ordered
      e.id in ids && throw(ArgumentError("Duplicate occurrence ID $(e.id)"))
      push!(ids, e.id)
      start < e.time <= stop && (last < e.time || ties === :course) ||
        throw(ArgumentError("Tied event or time outside (start, stop]"))
      i = e.individual
      i <= length(states) || throw(ArgumentError("Unknown individual $i"))
      haskey(graph.index, e.transition) || throw(ArgumentError("Unknown transition $(e.transition)"))
      edge = transition(graph, e.transition)
      current[i] === edge.from || throw(ArgumentError("Illegal transition $(edge.name) for person $i"))
      offsets[i+1] += 1
      current[i] = edge.to
      last = e.time
    end
    cumsum!(offsets, offsets)
    order = Vector{Int}(undef, length(ordered))
    next = copy(offsets)
    for (k, e) in enumerate(ordered)
      i = e.individual
      next[i] += 1
      order[next[i]] = k
    end
    return new(graph, states, (start, stop), ordered, ties, inferred_window, offsets, order)
  end

  function History(h::History)
    return new(h.graph, copy(h.initial), h.window, copy(h.events), h.ties,
               h.inferred_window, copy(h.offsets), copy(h.order))
  end
end

individuals(h::History) = length(h.initial)
Base.length(h::History) = length(h.events)
Base.iterate(h::History, args...) = iterate(h.events, args...)
Base.eltype(::Type{History}) = Event
Base.copy(h::History) = History(h)

# A time edit cannot supply missing follow-up information.
function _with_events(h::History, events)
  return History(h.graph, h.initial, h.window, events;
                 ties=h.ties, inferred_window=h.inferred_window)
end

"""Iterate over a person's jumps in time order."""
function events_for(h::History, i::Integer)
  checkbounds(h.initial, i)
  return (h.events[h.order[k]] for k in (h.offsets[i]+1):h.offsets[i+1])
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
  events[index] = Event(id, e.individual, e.transition, time)
  return _with_events(h, events)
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
