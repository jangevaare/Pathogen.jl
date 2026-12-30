# Contiguous slices of one reverse adjacency list.
const _RecipientList = typeof(view(Int[],1:0))
const _Recipients = Union{Nothing,Vector{_RecipientList}}

# Simulation can skip consecutive groups in the same order as an
# ordinary scan. One column per transition keeps pooled factors separate.
const _EXIT_BLOCK_SIZE = 64
struct _ExitBlock
  sum::_RateSum
  peak::Float64
end
struct _ExitBlocks
  n::Int
  base::Matrix{_ExitBlock}
  recipients::Matrix{_ExitBlock}
end

# This table contains one slot per potential individual exit, never one
# per pair. Only explicit sparse support requires a reverse index.
mutable struct _RateTable
  model::Any
  reverse::Vector{_Recipients}
  pooled::BitVector
  source::Vector{_RateSum}
  recipient::Vector{_RateSum}
  slots::Vector{Float64}
  blocks::Union{Nothing,_ExitBlocks}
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
                           Float64[], nothing, Float64[], _RateSum(), Float64[], Tuple{Float64,Float64}[],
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

# Only maintain subtotals during large simulations where a jump
# typically updates a small part of the table. Replay never draws exits.
function _exit_blocks(table,m)
  n = length(m.initial)
  n >= 512 || return nothing
  for (k,r) in enumerate(values(m.rates))
    r isa SourceRates && !table.pooled[k] || continue
    reverse = table.reverse[k]
    reverse === nothing && return nothing
    # Maintaining the subtotals can outweigh a scan at high degree.
    sum(length,reverse)/n <= n/20 || return nothing
  end
  base = Matrix{_ExitBlock}(undef,cld(n,_EXIT_BLOCK_SIZE),length(table.pooled))
  recipients = any(table.pooled) ? similar(base) : similar(base,0,0)
  return _ExitBlocks(n,base,recipients)
end

function _exit_block(values,n,b,k)
  offset = (k-1)*n
  lo = offset+(b-1)*_EXIT_BLOCK_SIZE+1
  hi = offset+min(n,b*_EXIT_BLOCK_SIZE)
  total = foldl(_add_rate,view(values,lo:hi);init=_RateSum())
  return _ExitBlock(total,_value(total))
end

function _refresh_blocks!(table,blocks)
  for k in axes(blocks.base,2), b in axes(blocks.base,1)
    base = _exit_block(table.slots,blocks.n,b,k)
    isfinite(base.peak) || return false
    blocks.base[b,k] = base
    if table.pooled[k]
      receivers = _exit_block(table.slot_residual,blocks.n,b,k)
      isfinite(receivers.peak) || return false
      blocks.recipients[b,k] = receivers
    end
  end
  return true
end

# Rebuild from the updated slots if the block loses a dominant term.
# If a partial sum overflows the ordinary scan is always available.
function _change_block!(table,blocks,i,k,old,new,pooled=false)
  old == new && return
  cells = pooled ? blocks.recipients : blocks.base
  b = cld(i,_EXIT_BLOCK_SIZE)
  block = cells[b,k]
  total = _add_rate(_add_rate(block.sum,-old),new)
  value = _value(total)
  if !isfinite(value) || _cancellation(block.peak,value)
    slots = pooled ? table.slot_residual : table.slots
    cells[b,k] = _exit_block(slots,blocks.n,b,k)
    isfinite(cells[b,k].peak) || (table.blocks = nothing)
  else
    cells[b,k] = _ExitBlock(total,max(block.peak,value))
  end
  return nothing
end

function _find_exit_block(table,blocks,threshold)
  for k in axes(blocks.base,2)
    pooled = table.pooled[k]
    pressure = _value(table.source[k])
    for b in axes(blocks.base,1)
      amount = _value(blocks.base[b,k].sum)
      pooled && (amount += pressure * _value(blocks.recipients[b,k].sum))
      if threshold < amount
        return threshold,(k-1)*blocks.n+(b-1)*_EXIT_BLOCK_SIZE+1
      end
      threshold -= amount
    end
  end
  return threshold,length(table.slots)+1
end
