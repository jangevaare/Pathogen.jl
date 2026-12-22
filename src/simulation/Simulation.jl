"""
    Simulation(population, [initial,] risk_functions, risk_parameters)
    Simulation(ILM, population, [initial,] risk_functions, risk_parameters)
    Simulation(population, [initial,] risk_functions, risk_parameters, substitution_model)

Set up a one-pass TN-ILM, conventional ILM or PhyloILM. Initial states
default to susceptible. The conventional simulation adds contributing
rates on demand and leaves both the network and pair-rate storage empty.
Use `Simulation(model::EpidemicModel, parameters)` for a finite graph
with explicit process follow-up. Call [`simulate!`](@ref) to run.
"""
mutable struct Simulation{S,M<:AbstractILM,E,P,H,Z,C}
  model::E
  state::EpidemicState{H,Z,P}
  course::C
end

function Base.getproperty(sim::Simulation, name::Symbol)
  name === :parameters && return sim.state.parameters
  name === :history && return sim.state.history
  name === :sources && return sim.state.transmissions
  return getfield(sim, name)
end

const _simulation_fields = (:model, :state, :parameters, :history, :sources, :course)
Base.propertynames(::Simulation, private::Bool=false) = _simulation_fields

# A continuing one-pass simulation uses fixed date columns and optional
# pair tables. The clock can stop at a jump count rather than a fixed date.
mutable struct _CourseClock{S,R}
  time::Float64
  iterations::Int
  disease_states::DiseaseStates
  transmission_rates::R
  event_rates::EventRates{S}
  rates_dirty::Bool
end

function _course_simulation(::Type{M}, pop, states, rf::RiskFunctions{S}, rp, sm, time) where {S,M}
  length(states) == individuals(pop) ||
    throw(DimensionMismatch("Expected one initial state per individual"))
  all(s -> s in S, states) || throw(ArgumentError("Initial state outside the disease course"))
  tr = M === ILM ? nothing : TransmissionRates(length(states))
  rates = initialize(EventRates, tr, states, pop, rf, rp)
  net = M === ILM ? nothing : TransmissionNetwork(states)
  clock = _CourseClock(time, 0, copy(states), tr, rates, false)
  genetics = M === PhyloILM ? GeneticData(sm; root=:legacy) : nothing
  model = _one_pass_model(M, pop, states, rf, nothing, genetics, nothing)
  parameters = (risk=rp, substitution=sm)
  return Simulation{S,M,typeof(model),typeof(parameters),Events{S},typeof(net),typeof(clock)}(
    model, EpidemicState(Events{S}(states), net, parameters), clock)
end

function Base.getproperty(sim::Simulation{S}, name::Symbol) where S<:DiseaseStateSequence
  name === :events && return _stored_history(sim.state)
  name === :history && return sim.state.history
  name === :parameters && return sim.state.parameters
  name === :transmission_network && return _stored_links(sim.state)
  name === :sources && return sim.state.transmissions
  m = getfield(sim, :model)
  name === :model && return _model_with(m; window=sim.history.window)
  name === :population && return m.population
  name === :risk_functions && return _risk_functions(m)
  name === :risk_parameters && return sim.parameters.risk
  name === :substitution_model && return sim.parameters.substitution
  if name === :time || name === :iterations || name === :disease_states ||
     name === :event_rates || name === :transmission_rates
    return getfield(getfield(sim, :course), name)
  end
  return getfield(sim, name)
end

function Base.propertynames(sim::Simulation{S}, private::Bool=false) where S<:DiseaseStateSequence
  return (_simulation_fields..., :population, :risk_functions, :risk_parameters,
          :substitution_model, :events, :transmission_network,
          :time, :iterations, :disease_states, :transmission_rates, :event_rates)
end

function Simulation(::Type{M}, pop::Population, states::DiseaseStates, rf::RiskFunctions{S},
                    rp::RiskParameters{S}; time::Float64=0.0) where {S,M<:_NonSequenceILM}
  return _course_simulation(M, pop, states, rf, rp, nothing, time)
end

function Simulation(::Type{PhyloILM}, pop::Population, states::DiseaseStates, rf::RiskFunctions{S},
                    rp::RiskParameters{S}, sm::NASM; time::Float64=0.0) where S
  return _course_simulation(PhyloILM, pop, states, rf, rp, sm, time)
end

Simulation(pop::Population, states::DiseaseStates, rf::RiskFunctions, rp::RiskParameters,
           sm::NASM; kwargs...) = Simulation(PhyloILM, pop, states, rf, rp, sm; kwargs...)
Simulation(::Type{PhyloILM}, pop::Population, rf::RiskFunctions, rp::RiskParameters,
           sm::NASM; kwargs...) = Simulation(PhyloILM, pop, fill(State_S, individuals(pop)), rf, rp, sm; kwargs...)

Simulation(pop::Population, states::DiseaseStates, rf::RiskFunctions{S},
           rp::RiskParameters{S}; kwargs...) where S =
  Simulation(TNILM, pop, states, rf, rp; kwargs...)

function Simulation(model::Type{<:_NonSequenceILM}, pop::Population,
                    rf::RiskFunctions{S}, rp::RiskParameters{S}; time::Float64=0.0) where S
  return Simulation(model, pop, fill(State_S, individuals(pop)), rf, rp; time=time)
end

function Simulation(
  pop::Population,
  rf::RiskFunctions{S},
  rp::RiskParameters{S},
  sm::NASM;
  time::Float64 = 0.0) where {
    S <: DiseaseStateSequence}
  return Simulation(pop, fill(State_S, individuals(pop)), rf, rp, sm, time=time)
end

function Simulation(
  pop::Population,
  rf::RiskFunctions{S},
  rp::RiskParameters{S};
  time::Float64 = 0.0) where {
    S <: DiseaseStateSequence}
  return Simulation(pop, fill(State_S, individuals(pop)), rf, rp, time=time)
end

function Base.show(
  io::IO,
  x::Simulation{S, M}) where {
    S <: DiseaseStateSequence,
    M <: AbstractILM}
  y = "$S $M epidemic simulation @ time = $(round(x.time, digits=2))\n"
  for s in convert(DiseaseStates, S)
    y *= "\n$s = $(sum(x.disease_states .== Ref(s)))"
  end
  return print(io, y)
end
