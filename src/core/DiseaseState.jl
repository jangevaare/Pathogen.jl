primitive type DiseaseState 8 end

DiseaseState(x::UInt8) = reinterpret(DiseaseState, x)
Base.UInt8(x::DiseaseState) = reinterpret(UInt8, x)

# `DiseaseState` const representations
const State_S = DiseaseState(0b0001)
const State_E = DiseaseState(0b0010)
const State_I = DiseaseState(0b0100)
const State_R = DiseaseState(0b1000)

const DiseaseStates = Vector{DiseaseState}

# Labels and plot colors share a fixed order. Avoid creating masks on each lookup.
function _state_index(x::DiseaseState)
  i = findfirst(isequal(x), (State_S, State_E, State_I, State_R))
  i === nothing && throw(ArgumentError("Unknown DiseaseState code $(UInt8(x))"))
  return i
end

Base.convert(::Type{Char}, x::DiseaseState) = ('S', 'E', 'I', 'R')[_state_index(x)]

function Base.show(io::IO, x::DiseaseState)
  return print(io, convert(Char, x))
end

Base.convert(::Type{DiseaseStates}, x::Type{SEIR}) = [State_S, State_E, State_I, State_R]
Base.convert(::Type{DiseaseStates}, x::Type{SEI}) = [State_S, State_E, State_I]
Base.convert(::Type{DiseaseStates}, x::Type{SIR}) = [State_S, State_I, State_R]
Base.convert(::Type{DiseaseStates}, x::Type{SI}) = [State_S, State_I]

Base.convert(::Type{Tuple}, x::Type{SEIR}) = (State_S, State_E, State_I, State_R)
Base.convert(::Type{Tuple}, x::Type{SEI}) = (State_S, State_E, State_I)
Base.convert(::Type{Tuple}, x::Type{SIR}) = (State_S, State_I, State_R)
Base.convert(::Type{Tuple}, x::Type{SI}) = (State_S, State_I)

Base.iterate(::Type{S}, v...) where {S <: DiseaseStateSequence} = iterate(convert(Tuple, S), v...)
