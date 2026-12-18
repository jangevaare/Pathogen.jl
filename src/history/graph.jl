"""
    Transition(name, from, to; acquisition=false)

One possible jump in a disease graph. Different causes can have the same
endpoints. Mark the jump that starts an episode with `acquisition=true`,
even if infectiousness begins later.
"""
struct Transition
  name::Symbol
  from::Symbol
  to::Symbol
  acquisition::Bool
end
Transition(name::Symbol, from::Symbol, to::Symbol; acquisition::Bool=false) =
  Transition(name, from, to, acquisition)

"""
    DiseaseGraph(states, transitions; infectious=[], episode_states=nothing, labels=Dict(), colors=Dict())
    DiseaseGraph(SI | SIR | SEI | SEIR)
    DiseaseGraph(:SIS | :SIRS | :SEIRS)

Define a finite state graph. Names are local to this graph. A person in
an `infectious` state can contribute to another person's acquisition rate.
A pair rate can further restrict that contribution. A state without exits
is absorbing. Labels and plot colors can be overridden by state name.

An episode starts at an acquisition. By default, `episode_states` includes
acquisition destinations, infectious states and their precursors reachable
without another acquisition. An initially latent person has an entry episode,
an initially recovered person has none. Override this set to specify additional
states, for example to permit sampling during convalescence.
"""
struct DiseaseGraph
  states::Vector{Symbol}
  transitions::Vector{Transition}
  infectious::Set{Symbol}
  episode_states::Set{Symbol}
  index::Dict{Symbol,Int}
  outgoing::Dict{Symbol,Vector{Int}}
  labels::Dict{Symbol,String}
  colors::Dict{Symbol,Any}

  function DiseaseGraph(states, transitions; infectious=Symbol[], episode_states=nothing,
                        labels=Dict(), colors=Dict())
    names = Symbol[states...]
    edges = Transition[transitions...]
    isempty(names) && throw(ArgumentError("A graph needs at least one state"))
    allunique(names) || throw(ArgumentError("Repeated state name"))
    allunique([t.name for t in edges]) || throw(ArgumentError("Repeated transition name"))
    all(s -> s in names, infectious) || throw(ArgumentError("Unknown infectious state"))
    all(s -> s in names, keys(labels)) && all(s -> s in names, keys(colors)) ||
      throw(ArgumentError("Unknown plot state"))
    outgoing = Dict(s => Int[] for s in names)
    index = Dict{Symbol,Int}()
    for (k, edge) in enumerate(edges)
      edge.from in names && edge.to in names ||
        throw(ArgumentError("Unknown endpoint of $(edge.name)"))
      edge.from != edge.to || throw(ArgumentError("A jump must change state"))
      index[edge.name] = k
      push!(outgoing[edge.from], k)
    end
    active = Set{Symbol}(infectious)
    for edge in edges
      edge.acquisition && push!(active, edge.to)
    end
    if episode_states === nothing
      # Mark latent stages by walking back to, but never across, acquisitions.
      changed = true
      while changed
        changed = false
        for edge in edges
          if !edge.acquisition && edge.to in active && !(edge.from in active)
            push!(active, edge.from)
            changed = true
          end
        end
      end
    else
      issubset(active, episode_states) && issubset(episode_states, names) ||
        throw(ArgumentError("Episode states must include every infectious state and acquisition destination"))
      active = Set{Symbol}(episode_states)
      for edge in edges
        !edge.acquisition && edge.to in active && !(edge.from in active) &&
          throw(ArgumentError("$(edge.name) must start an episode or continue a previous one"))
      end
    end
    return new(names, edges, Set{Symbol}(infectious), active, index, outgoing,
               Dict(s => string(get(labels, s, s)) for s in names), Dict{Symbol,Any}(colors))
  end
end

"""Return the transition definition with the given local name."""
transition(g::DiseaseGraph, name::Symbol) = g.transitions[g.index[name]]

# The same definitions determine the columns in the compact one-pass storage.
DiseaseGraph(::Type{S}) where S <: DiseaseStateSequence =
  DiseaseGraph(convert(Tuple, S), _course(S); infectious=[State_I])

function DiseaseGraph(name::Symbol)
  acquire = Transition(:acquire, :S, :I; acquisition=true)
  if name === :SIS
    return DiseaseGraph([:S, :I], [acquire, Transition(:recover, :I, :S)]; infectious=[:I])
  elseif name === :SIRS
    return DiseaseGraph([:S, :I, :R], [acquire, Transition(:recover, :I, :R),
                                       Transition(:wane, :R, :S)]; infectious=[:I])
  elseif name === :SEIRS
    return DiseaseGraph([:S, :E, :I, :R],
      [Transition(:acquire, :S, :E; acquisition=true), Transition(:progress, :E, :I),
       Transition(:recover, :I, :R), Transition(:wane, :R, :S)]; infectious=[:I])
  end
  throw(ArgumentError("Expected :SIS, :SIRS or :SEIRS, or define a graph with states and transitions"))
end

function Base.show(io::IO, g::DiseaseGraph)
  print(io, "DiseaseGraph(", join(g.states, ", "), " with ", length(g.transitions), " transitions)")
end
