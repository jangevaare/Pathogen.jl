# Names are ordinary Julia symbols. Their meaning belongs to a disease graph.
"""Alias for `Symbol`. State names are local to a disease graph."""
const DiseaseState = Symbol
"""Alias for `Vector{Symbol}`, for example `[:I, :S, :S]` in roster order."""
const DiseaseStates = Vector{Symbol}
"""The symbol `:S`, meaning susceptible in the standard courses."""
const State_S = :S
"""The symbol `:E`, meaning exposed and still latent in the standard courses."""
const State_E = :E
"""The symbol `:I`, meaning infectious in the standard courses."""
const State_I = :I
"""The symbol `:R`, meaning removed in the standard courses."""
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
