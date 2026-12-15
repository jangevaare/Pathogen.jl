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
  return [x[i] for i = 1:length(x)]
end

function Base.convert(::Type{Array{Float64, 2}},
                      x::Vector{<:RiskParameters{T}}) where T <: DiseaseStateSequence
  isempty(x) && return Matrix{Float64}(undef, 0, 0)
  width = length(first(x))
  all(row -> length(row) == width, x) || throw(DimensionMismatch("Parameter counts must match"))
  return Float64[row[j] for row in x, j in 1:width]
end

function _like(x::RiskParameters{T}, v::Vector{Float64}) where T <: DiseaseStateSequence
  indices = _indices(x, zeros=false)
  if indices[end] != length(v)
    @error "Incompatiable parameter vector"
  end
  if T == SEIR
    return RiskParameters{T}(v[1:(indices[1])],
                             v[(indices[1]+1):(indices[2])],
                             v[(indices[2]+1):(indices[3])],
                             v[(indices[3]+1):(indices[4])],
                             v[(indices[4]+1):(indices[5])],
                             v[(indices[5]+1):(indices[6])])
  elseif T in (SEI, SIR)
    return RiskParameters{T}(v[1:(indices[1])],
                             v[(indices[1]+1):(indices[2])],
                             v[(indices[2]+1):(indices[3])],
                             v[(indices[3]+1):(indices[4])],
                             v[(indices[4]+1):(indices[5])])
  elseif T == SI
    return RiskParameters{T}(v[1:(indices[1])],
                             v[(indices[1]+1):(indices[2])],
                             v[(indices[2]+1):(indices[3])],
                             v[(indices[3]+1):(indices[4])])
  end
end
