struct TransmissionNetwork <: AbstractTN
  external::BitArray{1}
  internal::SparseMatrixCSC{Bool, Int}

  function TransmissionNetwork(individuals::Integer)
    return new(falses(individuals), spzeros(Bool, individuals, individuals))
  end

  function TransmissionNetwork(external::AbstractVector{Bool},
                               internal::AbstractMatrix{Bool})
    if !(length(external) == size(internal, 1) == size(internal, 2))
      error("Mismatched BitArray sizes")
    end
    multiple_exposures = findall((sum(internal, dims=1)[:] .+ external) .> 1)
    if length(multiple_exposures) > 0
      error("Multiple exposures detected for individual(s): $multiple_exposures")
    end
    return new(BitVector(external), sparse(internal))
  end

  function TransmissionNetwork(starting_states::DiseaseStates)
    return new(starting_states .!= Ref(State_S), spzeros(Bool, length(starting_states), length(starting_states)))
  end
end

"""
    innerjoin(x::TransmissionNetwork, y::TransmissionNetwork)

Return links present in both one-pass networks on the same roster,
including shared external acquisitions.
"""
function innerjoin(x::TN, y::TN) where {TN <: TransmissionNetwork}
  return TN(x.external .* y.external, x.internal .* y.internal)
end

"""
    leftantijoin(x::TransmissionNetwork, y::TransmissionNetwork)

Keep the links of `x` that are absent in `y`, comparing the same
roster and checking external and internal origins separately.
"""
function leftantijoin(x::TN, y::TN) where {TN <: TransmissionNetwork}
  return TN(x.external .* .!y.external, x.internal .- (x.internal .* y.internal) .> 0)
end

# Build outgoing adjacency once for traversal. Sparse columns provide
# direct access to the (at most one) parent of each recipient.
function _children(network::TransmissionNetwork)
  children = [Int[] for _ in 1:individuals(network)]
  for recipient in 1:individuals(network), k in nzrange(network.internal, recipient)
    if nonzeros(network.internal)[k]
      push!(children[rowvals(network.internal)[k]], recipient)
    end
  end
  return children
end

function _source(id::Int, network::TransmissionNetwork)
  for k in nzrange(network.internal, id)
    if nonzeros(network.internal)[k]
      return rowvals(network.internal)[k]
    end
  end
  return nothing
end

# These traversals are for the lossless one-pass network. Recurrent
# transmission paths must follow episode links instead.
function _pathway_from(id::Union{Int,Nothing}, network::TransmissionNetwork;
                       depth::Real=Inf, include_id::Bool=true, children=nothing)
  if id !== nothing && !network.external[id] && _source(id, network) === nothing
    return nothing
  end
  path = id === nothing ? Union{Nothing,Int}[nothing] : Int[id]
  limit = individuals(network) + (id === nothing)
  first, level = 1, 0
  while first <= length(path) && level + 1 <= depth
    last = length(path)
    for k in first:last
      j = path[k]
      if j === nothing
        append!(path, findall(network.external))
      else
        append!(path, children === nothing ? findall(network.internal[j, :]) : children[j])
      end
    end
    length(path) <= limit || throw(ArgumentError("Cycle in the person network"))
    first = last + 1
    level += 1
  end
  include_id || popfirst!(path)
  return path
end

function _pathway_to(id::Int, network::TransmissionNetwork;
                     depth::Real=Inf, include_id::Bool=true)
  parent = _source(id, network)
  network.external[id] || parent !== nothing || return nothing
  path = Union{Nothing,Int}[id]
  while length(path) < depth && parent !== nothing
    length(path) < individuals(network) || throw(ArgumentError("Cycle in the person network"))
    push!(path, parent)
    parent = _source(parent, network)
  end
  push!(path, parent)
  include_id || popfirst!(path)
  return path
end
