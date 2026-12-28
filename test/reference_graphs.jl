# Several exact reference calculations use named transitions. Keep the
# test vocabulary local so the public presets have one interpretation.
import Pathogen: EpidemicModel
function _benchmark_graph(states)
  edges = Transition[]
  for k in 2:length(states)
    destination = states[k]
    name = destination === :E ? :exposure : destination === :I ? :infection : :removal
    push!(edges, Transition(name, states[k-1], destination; acquisition=k == 2))
  end
  return DiseaseGraph(states, edges; infectious=[:I])
end
DiseaseGraph(::typeof(SI)) = _benchmark_graph((:S, :I))
DiseaseGraph(::typeof(SIR)) = _benchmark_graph((:S, :I, :R))
DiseaseGraph(::typeof(SEI)) = _benchmark_graph((:S, :E, :I))
DiseaseGraph(::typeof(SEIR)) = _benchmark_graph((:S, :E, :I, :R))

function EpidemicModel(family::Type{<:AbstractILM}, preset::Union{typeof(SI),typeof(SIR),typeof(SEI),typeof(SEIR)},
                       population::Population, initial, window, rates::NamedTuple; kwargs...)
  return EpidemicModel(family, DiseaseGraph(preset), population, initial, window, rates; kwargs...)
end
