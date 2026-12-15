abstract type AbstractRisk{T <: DiseaseStateSequence} end

# Constructor order is also the order used for indexing and flat parameter vectors.
_common_groups(x) = (x.sparks, x.susceptibility, x.infectivity, x.transmissibility)
_risk_groups(x::AbstractRisk{SI})   = _common_groups(x)
_risk_groups(x::AbstractRisk{SEI})  = (_common_groups(x)..., x.latency)
_risk_groups(x::AbstractRisk{SIR})  = (_common_groups(x)..., x.removal)
_risk_groups(x::AbstractRisk{SEIR}) = (_common_groups(x)..., x.latency, x.removal)

_group_length(group) = isnothing(group) ? 0 : length(group)
_copy_group(group) = isnothing(group) ? nothing : copy(group)

Base.length(x::AbstractRisk) = sum(_group_length, _risk_groups(x))

function Base.getindex(x::AbstractRisk, i::Int)
  i > 0 || throw(BoundsError(x, i))
  remaining = i
  for group in _risk_groups(x)
    n = _group_length(group)
    remaining <= n && return group[firstindex(group) + remaining - 1]
    remaining -= n
  end
  throw(BoundsError(x, i))
end
