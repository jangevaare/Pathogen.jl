# Edits describe the proposed explanation. The probability of choosing it,
# including the inverse, belongs to the transition that proposes the edits.
struct Retime
  id::Int
  time::Float64
end
Retime(e::Event, time) = Retime(e.id, time)

struct ReplacePath
  individual::Int
  events::Vector{Event}
end

struct Reattach
  child::EpisodeID
  source::Union{Nothing,EpisodeID}
end

struct SetParameter{T}
  name::Symbol
  value::T
end

# Apply all dates and paths before asking History to check legality.
# A time can coincide with a jump that will also be moved. A path can
# withdraw an acquisition whose outgoing links will be replaced below.
function _edited_history(h, dates, paths)
  isempty(dates) && isempty(paths) && return h
  events = Event[]
  sizehint!(events, length(h))
  moved = 0
  for e in h
    haskey(paths, e.individual) && continue
    if haskey(dates, e.id)
      time = dates[e.id]
      isfinite(time) || return nothing
      push!(events, Event(time, e))
      moved += 1
    else
      push!(events, e)
    end
  end
  moved == length(dates) || return nothing
  for (i, path) in paths
    1 <= i <= length(h.initial) && all(e -> e.individual == i, path) || return nothing
    append!(events, path)
  end
  try
    return _with_events(h, events)
  catch err
    err isa ArgumentError || rethrow()
    return nothing
  end
end

function _retime(h::History, edit::Retime)
  return _edited_history(h, Dict(edit.id => edit.time), Dict{Int,Vector{Event}}())
end

function _replace_path(h::History, edit::ReplacePath)
  return _edited_history(h, Dict{Int,Float64}(), Dict(edit.individual => edit.events))
end

# Drop the incoming link of a deleted acquisition. A surviving child
# cannot keep an invalid parent. The joint score will reject such a
# proposal unless the move also supplies a supported replacement link.
function _edited_links(links, h, paths, parents)
  if links === nothing
    isempty(parents) || throw(ArgumentError("Reattachment requires retained transmissions"))
    return nothing
  end
  isempty(paths) && isempty(parents) && return links
  remaining = isempty(paths) ? nothing : Set(EpisodeID(e.individual,e.id) for e in acquisitions(h))
  updated = Transmission[]
  sizehint!(updated,length(links))
  for link in links
    child = link.child
    remaining === nothing || child in remaining || continue
    parent = pop!(parents, child, link.source)
    push!(updated, Transmission(child, parent))
  end
  for (child,parent) in parents
    push!(updated, Transmission(child, parent))
  end
  return updated
end

function _set_parameter(p::NamedTuple, change::SetParameter)
  name = change.name
  haskey(p, name) || throw(ArgumentError("Unknown parameter $name"))
  # Scalar coordinates with priors use Float64 at initialization and replay.
  x = getproperty(p,name) isa Float64 && change.value isa Real ? Float64(change.value) : change.value
  return merge(p, NamedTuple{(name,)}((x,)))
end

# Applying the edit never mutates its inputs. Replacing the same path,
# date, parent or parameter twice is ambiguous, even when the values agree.
function _stage(state::EpidemicState, edits)
  times = Dict{Int,Float64}()
  paths = Dict{Int,Vector{Event}}()
  parents = Dict{EpisodeID,Union{Nothing,EpisodeID}}()
  names = Set{Symbol}()
  p = state.parameters
  for edit in edits
    if edit isa Retime
      haskey(times,edit.id) && return nothing
      times[edit.id] = edit.time
    elseif edit isa ReplacePath
      haskey(paths,edit.individual) && return nothing
      paths[edit.individual] = edit.events
    elseif edit isa Reattach
      haskey(parents,edit.child) && return nothing
      parents[edit.child] = edit.source
    elseif edit isa SetParameter
      edit.name in names && return nothing
      push!(names,edit.name)
      p = _set_parameter(p,edit)
    else
      throw(ArgumentError("Unknown epidemic edit $(typeof(edit))"))
    end
  end
  h = _edited_history(state.history,times,paths)
  h === nothing && return nothing
  links = _edited_links(state.transmissions,h,paths,parents)
  return EpidemicState(h, links, p)
end
