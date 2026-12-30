# Contiguous slices of one reverse adjacency list.
const _RecipientList = typeof(view(Int[],1:0))
const _Recipients = Union{Nothing,Vector{_RecipientList}}

# This table contains one slot per potential individual exit, never one
# per pair. Only explicit sparse support requires a reverse index.
mutable struct _RateTable
  model::Any
  reverse::Vector{_Recipients}
  pooled::BitVector
  source::Vector{_RateSum}
  recipient::Vector{_RateSum}
  slots::Vector{Float64}
  # A nonpooled exit stores its rounding residual. A pooled exit
  # stores its recipient multiplier alongside its external rate.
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
