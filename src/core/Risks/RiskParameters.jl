"""
    RiskParameters{course}(groups...)

Values for a one-pass model, in the argument order of
[`RiskFunctions`](@ref) for the same course. Each group is a vector
or `nothing`. For instance, `RiskParameters{SIR}([0.01], [0.2],
nothing, nothing, [0.25])` passes `nothing` to the pair function and
the source function. Those two functions must accept it.
"""
struct RiskParameters{T <: DiseaseStateSequence, A, B, C, D, E, F} <: AbstractRisk{T}
  sparks::A
  susceptibility::B
  infectivity::C
  transmissibility::D
  latency::E
  removal::F
end

RiskParameters{SEIR}(ϵ::Union{Nothing, AbstractVector}, θs::Union{Nothing, AbstractVector}, κ::Union{Nothing, AbstractVector}, θt::Union{Nothing, AbstractVector}, θl::Union{Nothing, AbstractVector}, θr::Union{Nothing, AbstractVector}) =
  RiskParameters{SEIR, typeof(ϵ), typeof(θs), typeof(κ), typeof(θt), typeof(θl), typeof(θr)}(ϵ, θs, κ, θt, θl, θr)

RiskParameters{SEI}(ϵ::Union{Nothing, AbstractVector}, θs::Union{Nothing, AbstractVector}, κ::Union{Nothing, AbstractVector}, θt::Union{Nothing, AbstractVector}, θl::Union{Nothing, AbstractVector}) =
  RiskParameters{SEI, typeof(ϵ), typeof(θs), typeof(κ), typeof(θt), typeof(θl), Nothing}(ϵ, θs, κ, θt, θl, nothing)

RiskParameters{SIR}(ϵ::Union{Nothing, AbstractVector}, θs::Union{Nothing, AbstractVector}, κ::Union{Nothing, AbstractVector}, θt::Union{Nothing, AbstractVector}, θr::Union{Nothing, AbstractVector}) =
  RiskParameters{SIR, typeof(ϵ), typeof(θs), typeof(κ), typeof(θt), Nothing, typeof(θr)}(ϵ, θs, κ, θt, nothing, θr)

RiskParameters{SI}(ϵ::Union{Nothing, AbstractVector}, θs::Union{Nothing, AbstractVector}, κ::Union{Nothing, AbstractVector}, θt::Union{Nothing, AbstractVector}) =
  RiskParameters{SI, typeof(ϵ), typeof(θs), typeof(κ), typeof(θt), Nothing, Nothing}(ϵ, θs, κ, θt, nothing, nothing)

function Base.show(io::IO, x::RiskParameters{T}) where T <: DiseaseStateSequence
  return print(io, "$T model risk function parameters")
end

function Base.convert(::Type{Vector{Float64}},
                      x::RiskParameters{T}) where T <: DiseaseStateSequence
  return Float64[x[i] for i in 1:length(x)]
end

function Base.convert(::Type{Array{Float64, 2}},
                      x::AbstractVector{<:RiskParameters{T}}) where T <: DiseaseStateSequence
  isempty(x) && return Matrix{Float64}(undef, 0, 0)
  width = length(first(x))
  all(row -> length(row) == width, x) || throw(DimensionMismatch("Parameter counts must match"))
  return Float64[row[j] for row in x, j in 1:width]
end

Base.copy(x::RiskParameters{T}) where T = RiskParameters{T}(map(_copy_group, _risk_groups(x))...)

function _like(x::RiskParameters{T}, v::Vector{Float64}) where T
  groups = _risk_groups(x)
  offsets = cumsum([0, map(_group_length, groups)...])
  offsets[end] == length(v) || throw(DimensionMismatch("Parameter counts must match"))
  parts = ntuple(length(groups)) do i
    isnothing(groups[i]) ? nothing : v[(offsets[i] + 1):offsets[i + 1]]
  end
  return RiskParameters{T}(parts...)
end
