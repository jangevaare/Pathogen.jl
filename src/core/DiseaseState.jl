# Names are ordinary Julia symbols. Their meaning belongs to a disease graph.
const DiseaseState = Symbol
const DiseaseStates = Vector{Symbol}
const State_S = :S
const State_E = :E
const State_I = :I
const State_R = :R

# These one-pass courses have one column per transition destination. Only the
# compact Events representation relies on that property.
_course(::Type{SI}) = (Transition(:infection, :S, :I; acquisition=true),)
_course(::Type{SIR}) = (_course(SI)..., Transition(:removal, :I, :R))
_course(::Type{SEI}) = (Transition(:exposure, :S, :E; acquisition=true),
                        Transition(:infection, :E, :I))
_course(::Type{SEIR}) = (_course(SEI)..., Transition(:removal, :I, :R))
_destinations(::Type{S}) where S <: DiseaseStateSequence = map(t -> t.to, _course(S))
Base.convert(::Type{Tuple}, ::Type{S}) where S <: DiseaseStateSequence =
  (first(_course(S)).from, _destinations(S)...)
Base.convert(::Type{DiseaseStates}, ::Type{S}) where S <: DiseaseStateSequence =
  collect(convert(Tuple, S))
Base.iterate(::Type{S}, v...) where S <: DiseaseStateSequence = iterate(convert(Tuple, S), v...)
