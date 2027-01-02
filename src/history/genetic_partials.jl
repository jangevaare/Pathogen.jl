# All nodes in a component use the same alignment columns. Grouping stays
# valid when the tree changes but its set of samples and their bases do not.
struct _GeneticPatterns
  ids::Vector{Int}
  bases::Vector{BitMatrix}
  representatives::Vector{Int}
  multiplicities::Vector{Int}
end

struct _GeneticPartial
  branches::Vector{Tuple{Int,Float64}}
  values::Matrix{Float64}
end

struct _GeneticComponent
  patterns::_GeneticPatterns
  anchors::Dict{Tuple{Int,Int},Int}
  nodes::Vector{_GeneticPartial}
  score::Float64
end

struct _GeneticFrame
  model::NASM
  components::Dict{Int,_GeneticComponent}
end

mutable struct _GeneticCache
  accepted::Union{Nothing,_GeneticFrame}
  proposed::Union{Nothing,_GeneticFrame}
  evaluated::Bool
  bytes_per_frame::Int
end

# Two frames can coexist during a proposal. The limit covers the conditional
# matrices, with separate storage for the alignment, genealogy and scratch.
const _GENETIC_MATRIX_BYTES = 64 * 1024^2
_GeneticCache(; bytes_per_frame=_GENETIC_MATRIX_BYTES) = _GeneticCache(nothing, nothing, false, bytes_per_frame)

_start_genetic_proposal!(::Nothing) = nothing
function _start_genetic_proposal!(cache::_GeneticCache)
  cache.proposed = nothing
  cache.evaluated = true
  return nothing
end

_finish_genetic_proposal!(::Nothing, accepted) = nothing
function _finish_genetic_proposal!(cache::_GeneticCache, accepted)
  if accepted && cache.evaluated
    cache.accepted = cache.proposed
  end
  cache.proposed = nothing
  cache.evaluated = false
  return nothing
end

# Restrict model identity to immutable values supplied by SubstitutionModels.
# Custom models can have mutable fields or depend on other state.
_builtin_family(T) = T <: Union{JC69,K80,F81,F84,HKY85,TN93,GTR} &&
                     parentmodule(T) === PhyloModels.SubstitutionModels
_builtin_substitution(model) = _builtin_family(typeof(model))
_cacheable_substitution(model) = _builtin_substitution(model) && isbitstype(typeof(model))

# Retain at most one key per distinct pattern in the current block.
# Ambiguities and gaps are four base flags, just as in ordinary pruning.
# A million identical columns need one column of conditional probabilities.
function _pattern_block(rows, start, width)
  key = falses(4 * length(rows))
  patterns = Dict{BitVector,Int}()
  representatives = Int[]
  counts = Int[]
  stop = size(first(rows), 2)
  for site in start:stop
    for (i, bases) in enumerate(rows), k in 1:4
      key[4*(i-1) + k] = bases[k, site]
    end
    index = get(patterns, key, 0)
    if iszero(index)
      length(counts) < width || return representatives, counts, site
      push!(representatives, site)
      push!(counts, 0)
      index = length(counts)
      patterns[copy(key)] = index
    end
    counts[index] += 1
  end
  return representatives, counts, stop + 1
end

function _genetic_patterns(ids, sequences, previous, maxpatterns)
  nsites = length(sequences[first(ids)])
  nsites > 0 && maxpatterns < 1 && return nothing
  if previous !== nothing && previous.ids == ids &&
     all(j -> previous.bases[j] == sequences[ids[j]].data, eachindex(ids))
    return length(previous.representatives) <= maxpatterns ? previous : nothing
  end
  rows = BitMatrix[sequences[id].data for id in ids]
  all(row -> size(row, 2) == nsites, rows) ||
    throw(DimensionMismatch("Leaf sequences must have equal lengths"))
  if nsites <= maxpatterns
    representatives, _, multiplicities = PhyloModels._site_patterns(ids, sequences, nsites)
  else
    representatives, multiplicities, next = _pattern_block(rows, 1, maxpatterns)
    next > nsites || return nothing
  end
  return _GeneticPatterns(ids, copy.(rows), representatives, multiplicities)
end

function _partial_matches(nodes, id, branches, old_indices)
  id == 0 && return false
  old = nodes[id].branches
  length(old) == length(branches) || return false
  for k in eachindex(branches)
    child, distance = branches[k]
    isequal(old[k], (old_indices[child], distance)) || return false
  end
  return true
end

function _prune_partial!(values, branches, nodes, model, scratch)
  for (k, (child, distance)) in enumerate(branches)
    p = P(model, distance)
    if k == 1
      mul!(values, p, nodes[child].values)
    else
      mul!(scratch, p, nodes[child].values)
      values .*= scratch
    end
  end
  return values
end

function _root_partial_score(root, counts, model)
  frequencies = PhyloModels._π(model)
  limit = floatmin(Float64) / eps(Float64)
  score = 0.0
  for j in axes(root, 2)
    probability = 0.0
    for k in 1:4
      probability += frequencies[k] * root[k, j]
    end
    probability >= limit || return nothing
    score += counts[j] * log(probability)
  end
  return score
end

function _genetic_component(part, model, patterns, old)
  tree = part.tree
  n = length(tree.nodes)
  # Node numbers are contiguous even when sample IDs are sparse.
  row_for_node = zeros(Int, n)
  for (row, id) in enumerate(patterns.ids)
    row_for_node[part.leaves[id]] = row
  end
  anchors = sizehint!(Dict{Tuple{Int,Int},Int}(), n)
  node_anchors = Vector{Tuple{Int,Int}}(undef, n)
  nodes = Vector{_GeneticPartial}(undef, n)
  old_indices = zeros(Int, n)
  representatives = patterns.representatives
  scratch = nothing
  # Genealogy allocates parents before descendants. Numbering may change
  # after an edit. A node is identified by its smallest descendant sample
  # ID and the number of consecutive nodes with that ID below it.
  for node in n:-1:1
    branches = [(tree.branches[e].target, tree.branches[e].length) for e in tree.nodes[node].out]
    if isempty(branches)
      anchor = (patterns.ids[row_for_node[node]], 0)
    else
      id, depth = minimum(node_anchors[child] for (child, _) in branches)
      anchor = (id, depth + 1)
    end
    node_anchors[node] = anchor
    anchors[anchor] = node
    candidate = old === nothing ? 0 : get(old.anchors, anchor, 0)
    if old !== nothing && _partial_matches(old.nodes, candidate, branches, old_indices)
      # The incoming branch is excluded. A moved sample's bases can
      # still be reused while its parent's dated branch is recalculated.
      values = old.nodes[candidate].values
      old_indices[node] = candidate
    else
      values = Matrix{Float64}(undef, 4, length(representatives))
      if isempty(branches)
        source = patterns.bases[row_for_node[node]]
        for j in eachindex(representatives), k in 1:4
          values[k, j] = source[k, representatives[j]]
        end
      else
        if length(branches) > 1 && scratch === nothing
          scratch = similar(values)
        end
        _prune_partial!(values, branches, nodes, model, scratch)
      end
    end
    nodes[node] = _GeneticPartial(branches, values)
  end
  score = old_indices[1] == 1 ? old.score :
          _root_partial_score(nodes[1].values, patterns.multiplicities, model)
  score === nothing && return nothing
  return _GeneticComponent(patterns, anchors, nodes, score)
end

function _partial_genetic_score!(cache, trees, substitution, sequences)
  candidate = _GeneticFrame(substitution, Dict{Int,_GeneticComponent}())
  previous = cache.accepted
  remaining = cache.bytes_per_frame
  alignment_bytes = _GENETIC_MATRIX_BYTES
  result = 0.0
  for part in trees
    ids = sort!(collect(keys(part.leaves)))
    old = previous === nothing ? nothing : get(previous.components, first(ids), nothing)
    bytes_per_site = 4 * sizeof(Float64) * length(part.tree.nodes)
    # A compressed alignment may have many more columns than patterns.
    # Bound the separate base snapshots used to detect sequence edits.
    nbytes = sum(8 * cld(length(sequences[id].data), 64) for id in ids)
    patterns = nbytes > alignment_bytes ? nothing :
      _genetic_patterns(ids, sequences, old === nothing ? nothing : old.patterns,
                        div(remaining, bytes_per_site))
    component = nothing
    if patterns !== nothing
      reusable = old !== nothing && patterns === old.patterns && previous.model === substitution
      component = _genetic_component(part, _BranchModel(substitution), patterns, reusable ? old : nothing)
    end
    if component === nothing
      # The full evaluator handles oversize components in site blocks
      # and switches to log space for small or zero probabilities.
      leaves = _leaf_sequences(part, sequences)
      result += _sequence_loglikelihood(part.tree, substitution, leaves; matrix_bytes=cache.bytes_per_frame)
    else
      remaining -= bytes_per_site * length(patterns.representatives)
      alignment_bytes -= nbytes
      candidate.components[first(ids)] = component
      result += component.score
    end
  end
  cache.proposed = candidate
  return result
end
