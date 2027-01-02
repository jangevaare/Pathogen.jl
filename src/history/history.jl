function _window(window)
  length(window) == 2 || throw(ArgumentError("Specify the process start and stop"))
  a, b = Float64.(window)
  a < b && isfinite(b - a) ||
    throw(ArgumentError("Expected an increasing window of finite duration"))
  return (a, b)
end

function _initial(g, initial)
  isempty(initial) && throw(ArgumentError("The population is empty"))
  # A common entry state only needs one dictionary lookup.
  valid = initial isa Vector{Symbol} && allequal(initial) ?
          haskey(g.outgoing, first(initial)) : all(s -> haskey(g.outgoing, s), initial)
  valid || throw(ArgumentError("Invalid initial state"))
  return collect(Symbol, initial)
end

# Order same-day reports by disease stage. The transition table is an
# index for rates and can be populated in any order. For other processes
# there is no single progression, so retain the declared tie convention.
function _course_positions(graph)
  roles = _one_pass_edges(graph)
  roles === nothing && return graph.index
  order = Dict(roles.acquisition.name => 1)
  roles.onset != roles.acquisition && (order[roles.onset.name] = 2)
  roles.removal !== nothing && (order[roles.removal.name] = 3)
  return order
end

# Short gaps are common after replacing one path. Only use a bitmap
# when its size stays bounded by twice the number of events.
function _id_bitmap_size(events)
  largest = maximum(e -> e.id, events; init=0)
  return largest <= 2 * length(events) ? largest : nothing
end

# With m reserved IDs and at most k new events, the k lowest free
# positive IDs lie in 1:m+k. Ignore larger IDs only for finding gaps.
# The history still keeps and checks the supplied IDs in full.
function _reserved_ids(events,limit)
  taken = falses(limit)
  for e in events
    1 <= e.id <= limit && (taken[e.id] = true)
  end
  return taken
end

# Callers allocate in increasing order, advancing past each ID issued.
_free_id(taken,start) = something(findnext(!,taken,start))

# Only a private vector allocated for this one result can be consumed.
# Never wrap user inputs, a saved path or a reusable sweep buffer.
struct _FreshEvents
  events::Vector{Event}
end

"""
    History(model, events=Event[])

One complete history for a fixed roster. Use the entry states and
`(start, stop]` interval of the study. Each event specifies a change of
state and a date, for example `Event(2, :S => :I, 3.5)`. Construction
sorts a copy, assigns missing event IDs and checks for illegal changes,
duplicate IDs and ties. Keep the resulting event list read-only.

When conditioning on the first event, `ties=:course` can process
simultaneous changes in order of exposure, onset and removal for
one-pass courses. Within a stage, process people in roster order.
For other processes, use declared transition order then roster order.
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
    ordered = events isa _FreshEvents ? events.events : collect(Event, events)
    # Preserve any IDs that already identify links, then fill gaps for
    # events supplied without IDs. Resolve state pairs once at binding.
    if any(e -> e.id == 0 || !(e.transition isa Symbol), ordered)
      reserved = _reserved_ids(ordered,length(ordered))
      next_id = 1
      for (k, event) in enumerate(ordered)
        id = event.id
        if id == 0
          id = _free_id(reserved,next_id)
          next_id = id + 1
        end
        name = _edge_name(graph, event.transition)
        ordered[k] = Event(id, event.individual, name, event.time)
      end
    end
    sort!(ordered, by=e -> e.time)
    # Continuous dates rarely tie. Avoid a stage lookup per comparison
    # unless we actually have to order simultaneous events.
    if ties === :course && any(k -> ordered[k-1].time == ordered[k].time,2:length(ordered))
      positions = _course_positions(graph)
      sort!(ordered, by=e -> (e.time, get(positions, e.transition, 0), e.individual))
    end
    current = copy(states)
    # Index each person's chronological events without storing a second
    # set of dates, or allocating an array for every person.
    offsets = zeros(Int, length(states)+1)
    capacity = _id_bitmap_size(ordered)
    ids = capacity === nothing ? sizehint!(Set{Int}(),length(ordered)) : falses(capacity)
    last = start
    for e in ordered
      if ids isa BitVector
        ids[e.id] && throw(ArgumentError("Duplicate occurrence ID $(e.id)"))
        ids[e.id] = true
      else
        e.id in ids && throw(ArgumentError("Duplicate occurrence ID $(e.id)"))
        push!(ids, e.id)
      end
      start < e.time <= stop && (last < e.time || ties === :course) ||
        throw(ArgumentError("Tied event or time outside (start, stop]"))
      i = e.individual
      i <= length(states) || throw(ArgumentError("Unknown individual $i"))
      index = _transition_index(graph,e.transition)
      iszero(index) && throw(ArgumentError("Unknown transition $(e.transition)"))
      edge = graph.transitions[index]
      current[i] === edge.from || throw(ArgumentError("Illegal transition $(edge.name) for person $i"))
      offsets[i] += 1
      current[i] = edge.to
      last = e.time
    end
    cumsum!(offsets, offsets)
    order = Vector{Int}(undef, length(ordered))
    # Prefix sums give the last slot for each person. Fill from the
    # end so each cursor finishes at the preceding person's last slot.
    for k in reverse(eachindex(ordered))
      i = ordered[k].individual
      order[offsets[i]] = k
      offsets[i] -= 1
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
  return _with_events(h, _FreshEvents(events))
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
