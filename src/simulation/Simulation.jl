mutable struct Simulation{S,M<:AbstractILM,E,P,H,Z}
  model::E
  state::EpidemicState{H,Z,P}
end

function Base.getproperty(sim::Simulation, name::Symbol)
  name === :parameters && return sim.state.parameters
  name === :history && return sim.state.history
  name === :sources && return sim.state.transmissions
  return getfield(sim, name)
end

const _simulation_fields = (:model, :state, :parameters, :history, :sources)
Base.propertynames(::Simulation, private::Bool=false) = _simulation_fields
