"""
    EventObservations{S}(onsets[, removals])
    EventObservations{S}(ILM, onsets[, removals])
    EventObservations{S}(onsets[, removals], sequences)

Reported dates in roster order for the four compact courses. Include
removals for SIR and SEIR. Use `-Inf` for stages reached before entry
and `NaN` for absent reports. Pass matching initial states to `MCMC`.
A removal needs a reported onset or a known infection at entry.

Non-sequence observations select TN-ILM unless explicitly tagged
`ILM`. Supplying sequences selects PhyloILM. A `nothing`
sequence leaves the onset in the epidemic data without adding a sample
to the tree. See [`VisitSchedule`](@ref) and [`DelayedReports`](@ref)
for models that can infer the occurrence of unobserved episodes.
"""
struct EventObservations{S <: DiseaseStateSequence, M <: AbstractILM}
  infection::Vector{Float64}
  removal::Union{Nothing, Vector{Float64}}
  seq::Union{Nothing, Vector{Union{Nothing, GeneticSeq}}}

  function EventObservations{S}(::Type{M}, i::V,
                                r::V) where {
                                M <: _NonSequenceILM, V <: Vector{Float64},
                                S <: Union{SEIR, SIR}}
    if length(i) != length(r)
      throw(ErrorException("Length of infection and removal times must be equal"))
    end
    return new{S, M}(i, r, nothing)
  end

  function EventObservations{S}(::Type{M}, i::V) where {
                                M <: _NonSequenceILM, V <: Vector{Float64},
                                S <: Union{SEI, SI}}
    return new{S, M}(i, nothing, nothing)
  end


  function EventObservations{S}(i::Vector{Float64},
                                r::Vector{Float64},
                                seq::Vector{<:Union{Nothing, GeneticSeq}}) where {
                                S <: Union{SEIR, SIR}}
    if !(length(i) == length(r) == length(seq))
      throw(ErrorException("Length of infection times, removal times, and genetic sequence vectors must be equal"))
    end
    return new{S, PhyloILM}(i, r, seq)
  end

  function EventObservations{S}(i::Vector{Float64},
                                s::Vector{<:Union{Nothing, GeneticSeq}}) where {
                                S <: Union{SEI, SI}}
    if length(i) != length(s)
      throw(ErrorException("Length of infection time and genetic sequence vectors must be equal"))
    end
    return new{S, PhyloILM}(i, nothing, s)
  end
end

# Keep the historical non-sequence default. An explicit model tag travels
# with the data through MCMC initialization and copies sent to workers.
EventObservations{S}(i::Vector{Float64}) where S <: Union{SEI,SI} = EventObservations{S}(TNILM, i)
EventObservations{S}(i::Vector{Float64}, r::Vector{Float64}) where S <: Union{SEIR,SIR} =
  EventObservations{S}(TNILM, i, r)
EventObservations{S}(times::Matrix{Float64}) where S <: DiseaseStateSequence =
  EventObservations{S}(TNILM, times)

function EventObservations{S}(model::Type{<:_NonSequenceILM}, i::Array{Float64, 2}) where {
                              S <: Union{SEI, SI}}
  if size(i, 2) != 1
    throw(ErrorException("Invalid Array dimensions for observations of a $S model"))
  end
  return EventObservations{S}(model, i[:,1])
end

function EventObservations{S}(model::Type{<:_NonSequenceILM}, ir::Array{Float64, 2}) where {
                              S <: Union{SEIR, SIR}}
  if size(ir, 2) != 2
    throw(ErrorException("Invalid Array dimensions for observations of a $S model"))
  end
  return EventObservations{S}(model, ir[:, 1], ir[:, 2])
end

function EventObservations{S}(i::Array{Float64, 2},
                              s::Vector{<:Union{Nothing, GeneticSeq}}) where {
                              S <: Union{SEI, SI}}
  if size(i, 2) != 1
    throw(ErrorException("Invalid Array dimensions for observations of a $S model"))
  end
  return EventObservations{S}(i[:,1], s)
end

function EventObservations{S}(ir::Array{Float64, 2},
                              s::Vector{<:Union{Nothing, GeneticSeq}}) where {
                              S <: Union{SEIR, SIR}}
  if size(ir, 2) != 2
    throw(ErrorException("Invalid Array dimensions for observations of a $S model"))
  end
  return EventObservations{S}(ir[:, 1], ir[:, 2], s)
end

function individuals(x::EventObservations{S, M}) where {
                     S <: DiseaseStateSequence,
                     M <: AbstractILM}
  return length(x.infection)
end

function Base.show(io::IO,
                   x::EventObservations{S, M}) where {
                   S <: DiseaseStateSequence,
                   M <: AbstractILM}
  return print(io, "$S $M observations (n=$(individuals(x)))")
end

function Base.getindex(x::EventObservations{S, M},
                       new_state::DiseaseState) where {
                       S <: DiseaseStateSequence,
                       M <: AbstractILM}
  if new_state == State_I
    return x.infection
  elseif (new_state == State_R) && (State_R ∈ S)
    return x.removal
  else
    error("Unrecognized indexing disease state")
  end
end

function Base.getindex(x::EventObservations{S, M},
                       states::DiseaseStates) where {
                       S <: DiseaseStateSequence,
                       M <: AbstractILM}
  y = x[states[1]]
  for i = 2:length(states)
    y = hcat(y, x[states[i]])
  end
  return y
end

function Base.convert(::Type{Array{Float64, 2}}, x::EventObservations{S, M}) where {
                      S <: DiseaseStateSequence,
                      M <: AbstractILM}
  return State_R ∉ S ? reshape(copy(x[State_I]), :, 1) : hcat(x[State_I], x[State_R])
end

function Base.convert(::Type{Vector{Float64}}, x::EventObservations{S, M}) where {
                      S <: DiseaseStateSequence,
                      M <: AbstractILM}
  states = State_R ∉ S ? [State_I] : [State_I, State_R]
  return x[states][:]
end

function Base.minimum(x::EventObservations{S, M}) where {
                      S <: DiseaseStateSequence,
                      M <: AbstractILM}
  y = convert(Array{Float64, 2}, x)
  return minimum(y[.!isnan.(y)])
end

function Base.maximum(x::EventObservations{S, M}) where {
                      S <: DiseaseStateSequence,
                      M <: AbstractILM}
  y = convert(Array{Float64, 2}, x)
  return maximum(y[.!isnan.(y)])
end
