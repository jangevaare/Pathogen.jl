"""
    Acquisition(rate)

Mark a jump as the start of a new infection episode. This can precede
infectiousness. For example, in an SEIR study the acquisition is `:S => :E`
and the onset of infectiousness is `:E => :I`. Supply a total hazard for
an ILM, or use [`SourceRates`](@ref) to ask where infections came from.
"""
struct Acquisition{R}
  rate::R
end

"""
    AllCauses(from, to)

Select every cause of a change of state. For instance, if two routes
lead from `:S` to `:E`, use `AllCauses(:S, :E)` to count acquisitions
from both routes together, or `(:S, :E, :household)` to count only one.
A realized event must still specify its particular cause.
"""
struct AllCauses
  from::Symbol
  to::Symbol
end
AllCauses(states::Pair{Symbol,Symbol}) = AllCauses(first(states), last(states))

const _StatePair = Pair{Symbol,Symbol}
const _EdgeReference = Union{Symbol,_StatePair,NTuple{3,Symbol}}
const _EdgeSelector = Union{_EdgeReference,AllCauses}

# All public ways of identifying a jump meet here. Only a unique edge
# identifier enters the rate table, event list and source calculations.
function _edge_positions(g, from, to)
  haskey(g.outgoing, from) || throw(ArgumentError("Unknown starting state $from"))
  haskey(g.outgoing, to) || throw(ArgumentError("Unknown destination state $to"))
  positions = get(g.endpoints, from => to, nothing)
  positions === nothing && throw(KeyError(from => to))
  return positions
end

function _unique_position(edges, positions, from, to)
  if length(positions) != 1
    choices = join((edges[k].cause for k in positions), ", ")
    throw(ArgumentError("Several causes lead from $from to $to. Specify one of $choices."))
  end
  return only(positions)
end

function transition(g::DiseaseGraph, pair::_StatePair)
  positions = _edge_positions(g, first(pair), last(pair))
  return g.transitions[_unique_position(g.transitions, positions, first(pair), last(pair))]
end

function transition(g::DiseaseGraph, reference::NTuple{3,Symbol})
  from, to, cause = reference
  for k in _edge_positions(g, from, to)
    g.transitions[k].cause === cause && return g.transitions[k]
  end
  throw(ArgumentError("Unknown cause $cause for $from to $to"))
end

function _edge_name(g, reference)
  try
    return transition(g, reference).name
  catch error
    error isa KeyError || rethrow()
    throw(ArgumentError("No transition for $reference in this disease process"))
  end
end

_edge_names(g, reference::_EdgeReference) = (_edge_name(g, reference),)
_edge_names(g, reference::AllCauses) =
  Tuple(g.transitions[k].name for k in _edge_positions(g, reference.from, reference.to))

"""
    DiseaseProcess(states...; infectious=[], episode_states=nothing, labels=Dict(), colors=Dict())

Describe the changes a person can experience. Index by the state a person
leaves and the state they enter. Mark every new episode with
[`Acquisition`](@ref), even when symptoms and infectiousness start later.

```julia
disease = DiseaseProcess(:S, :I; infectious=[:I])
disease[:S, :I] = Acquisition(SourceRates(0.2, [0.0 0.7; 0.3 0.0]))
disease[:I, :S] = 0.5
```

The matrix in `SourceRates` has sources in rows and recipients in columns.
Here person 1 contributes 0.7 to the risk for person 2 when infectious.
A zero rate declares an allowed jump. Looking up an undeclared jump
raises a `KeyError`. Use a third index for distinct causes of the same
jump, for example `disease[:S, :I, :household]`. Give every parallel
cause a label. Declare `episode_states` to include additional stages,
such as convalescence, during which specimens can still be collected.

Assigning a new rate to an existing acquisition keeps its role. For
example, `d = SIS(0.5, 0.5)` followed by `d[:S,:I] = 0.6` still counts
infections. Use `Acquisition(rate)` to mark an existing jump as an
acquisition. To remove this role, declare a new process.

An epidemic model takes its own copy of the process. Callbacks must treat
their arguments and any captured data as read-only during an analysis.
"""
struct DiseaseProcess
  states::Vector{Symbol}
  infectious::Vector{Symbol}
  episode_states::Union{Nothing,Vector{Symbol}}
  labels::Dict{Symbol,String}
  colors::Dict{Symbol,Any}
  transitions::Vector{Transition}
  rates::Vector{Any}
end

function DiseaseProcess(states::Symbol...; infectious=Symbol[], episode_states=nothing,
                        labels=Dict(), colors=Dict())
  graph = DiseaseGraph(states, (); infectious=infectious, episode_states=episode_states,
                       labels=labels, colors=colors)
  active = episode_states === nothing ? nothing : collect(Symbol, episode_states)
  return DiseaseProcess(graph.states, collect(Symbol, infectious), active, graph.labels,
                        graph.colors, Transition[], Any[])
end

function _positions(d::DiseaseProcess, from, to)
  from in d.states || throw(ArgumentError("Unknown starting state $from"))
  to in d.states || throw(ArgumentError("Unknown destination state $to"))
  from === to && throw(ArgumentError("A jump must change state"))
  return findall(edge -> edge.from === from && edge.to === to, d.transitions)
end

function Base.getindex(d::DiseaseProcess, from::Symbol, to::Symbol, cause::Union{Symbol,Nothing}=nothing)
  positions = _positions(d, from, to)
  isempty(positions) && throw(KeyError(from => to))
  if cause === nothing
    return d.rates[_unique_position(d.transitions, positions, from, to)]
  end
  for k in positions
    d.transitions[k].cause === cause && return d.rates[k]
  end
  throw(KeyError((from, to, cause)))
end

function Base.setindex!(d::DiseaseProcess, value, from::Symbol, to::Symbol,
                        cause::Union{Symbol,Nothing}=nothing)
  positions = _positions(d, from, to)
  acquisition = value isa Acquisition
  rate = acquisition ? value.rate : value
  rate isa Real && _checked_rate(rate)
  if cause === nothing && !isempty(positions)
    # A pair may also update the only labelled cause. Keep its identity.
    cause = d.transitions[_unique_position(d.transitions, positions, from, to)].cause
  elseif cause !== nothing && any(k -> d.transitions[k].cause === nothing, positions)
    throw(ArgumentError("Name every cause of $from to $to when defining parallel transitions."))
  end
  name = cause === nothing ? Symbol(from, "→", to) : Symbol(from, "→", to, " (", cause, ")")
  existing = findfirst(k -> d.transitions[k].cause === cause, positions)
  # Editing the hazard must not turn an exposure into a progression.
  if existing !== nothing && d.transitions[positions[existing]].acquisition && !acquisition
    value = Acquisition(rate)
    acquisition = true
  end
  rate isa SourceRates && !acquisition &&
    throw(ArgumentError("Wrap SourceRates in Acquisition to identify the start of an episode."))
  edge = Transition(name, from, to, acquisition, cause)
  if existing !== nothing
    k = positions[existing]
    d.transitions[k] = edge
    d.rates[k] = value
    return d
  end
  push!(d.transitions, edge)
  push!(d.rates, value)
  return d
end

function Base.show(io::IO, d::DiseaseProcess)
  print(io, "DiseaseProcess(", join(d.states, ", "), " with ", length(d.transitions), " transitions)")
end

# The editable table can contain heterogeneous callbacks. At this boundary
# we take a snapshot and specialize the existing inner rate loops on each
# concrete entry of an ordered named tuple.
_check_inputs(rate) = nothing
_check_inputs(rate::Real) = _checked_rate(rate)
_check_inputs(rate::AbstractArray) = foreach(_checked_rate, rate)
_check_inputs(rate::SparseMatrixCSC) = foreach(_checked_rate, nonzeros(rate))

function _compile_process(d::DiseaseProcess)
  graph = DiseaseGraph(d.states, d.transitions; infectious=d.infectious,
                       episode_states=d.episode_states, labels=d.labels, colors=d.colors)
  names = Tuple(edge.name for edge in graph.transitions)
  rates = Tuple(value isa Acquisition ? value.rate : value for value in deepcopy(d.rates))
  foreach(_check_inputs, rates)
  return graph, NamedTuple{names}(rates)
end

function _preset(states, acquisition, rates...)
  process = DiseaseProcess(states...; infectious=[:I])
  process[:S, states[2]] = acquisition isa Acquisition ? acquisition : Acquisition(acquisition)
  for (position, rate) in enumerate(rates)
    destination = position + 2 <= length(states) ? states[position+2] : :S
    process[states[position+1], destination] = rate
  end
  return process
end

"""Susceptible → infectious. Infection lasts through follow-up."""
SI(acquisition) = _preset((:S, :I), acquisition)
"""Susceptible → infectious → removed. Removed individuals cannot be reinfected."""
SIR(acquisition, recovery) = _preset((:S, :I, :R), acquisition, recovery)
"""Susceptible → exposed → infectious. Acquisition starts the latent period."""
SEI(acquisition, latency) = _preset((:S, :E, :I), acquisition, latency)
"""Susceptible → exposed → infectious → removed. Supply rates in that order."""
SEIR(acquisition, latency, recovery) = _preset((:S, :E, :I, :R), acquisition, latency, recovery)
"""Return to susceptibility immediately after each infectious period."""
SIS(acquisition, recovery) = _preset((:S, :I), acquisition, recovery)
"""Return to susceptibility after a period of immunity."""
SIRS(acquisition, recovery, waning) = _preset((:S, :I, :R), acquisition, recovery, waning)
"""Allow a latent period and waning immunity in each episode."""
SEIRS(acquisition, latency, recovery, waning) =
  _preset((:S, :E, :I, :R), acquisition, latency, recovery, waning)
