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
  slot_residual::Vector{Float64}
  total::_RateSum
  slot_peak::Vector{Float64}
  pool_peak::Vector{Tuple{Float64,Float64}}
  total_peak::Float64
  active::Int
  jumps::Int
  edits::Int
end

_RateTable() = _RateTable(nothing, _Recipients[], falses(0), _RateSum[], _RateSum[],
                           Float64[], Float64[], _RateSum(), Float64[], Tuple{Float64,Float64}[],
                           0.0, 0, 0, 0)

function _resize_table!(table, n, edges)
  resize!(table.reverse, edges)
  resize!(table.pooled, edges)
  resize!(table.source, edges)
  resize!(table.recipient, edges)
  resize!(table.slots, n * edges)
  resize!(table.slot_residual, n * edges)
  resize!(table.slot_peak, n * edges)
  resize!(table.pool_peak, edges)
  return table
end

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
    _resize_table!(table, n, count)
    fill!(table.slots, 0.0)
    fill!(table.slot_residual, 0.0)
    fill!(table.slot_peak, 0.0)
    fill!(table.reverse, nothing)
    fill!(table.pooled, false)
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
