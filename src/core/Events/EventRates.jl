const _Recipients = Union{Nothing,Vector{Vector{Int}}}

# This table contains one slot per potential individual exit, never one
# per pair. Only explicit sparse support requires a reverse index.
mutable struct _RateTable
  model::Any
  reverse::Vector{_Recipients}
  pooled::BitVector
  source::Vector{_RateSum}
  recipient::Vector{_RateSum}
  slots::Vector{Float64}
  total::_RateSum
  active::Int
  jumps::Int
  edits::Int
end

_RateTable() = _RateTable(nothing, _Recipients[], falses(0), _RateSum[], _RateSum[],
                           Float64[], _RateSum(), 0, 0, 0)

# For the one-pass courses each edge has a different destination.
# The familiar exposure, infection and removal columns are views of
# the same exit slots used for every graph.
struct EventRates{T<:DiseaseStateSequence}
  graph::DiseaseGraph
  table::_RateTable
  n::Int
  function EventRates{T}(n::Integer) where T<:DiseaseStateSequence
    graph = DiseaseGraph(T)
    table = _RateTable()
    count = length(graph.transitions)
    resize!(table.slots, count * n)
    fill!(table.slots, 0.0)
    fill!(resize!(table.reverse, count), nothing)
    fill!(resize!(table.pooled, count), false)
    resize!(table.source, count)
    resize!(table.recipient, count)
    return new{T}(graph, table, n)
  end
end

individuals(x::EventRates) = x.n

function _column(x::EventRates, k)
  n = x.n
  return view(x.table.slots, (k-1)*n+1:k*n)
end

function Base.getproperty(x::EventRates{T}, name::Symbol) where T
  name in (:exposure, :infection, :removal) || return getfield(x, name)
  k = findfirst(e -> e.name === name, _course(T))
  return k === nothing ? nothing : _column(x, k)
end

function Base.getindex(x::EventRates{T}, state::Symbol) where T
  k = findfirst(e -> e.to === state, _course(T))
  k === nothing && throw(ArgumentError("Unknown destination $state"))
  return _column(x, k)
end

Base.sum(x::EventRates) = sum(x.table.slots)
