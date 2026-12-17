# Build outgoing adjacency once for traversal; sparse columns already provide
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

function _pathway_from(
  id::Int64,
  network::TransmissionNetwork;
  depth::Real=Inf,
  include_id::Bool=true,
  children=nothing)

  local path
  if network.external[id] || _source(id, network) !== nothing
    path = Int64[]
    push!(path, id)
    path_lengths = [0]
    while (length(path) > path_lengths[end]) & (depth >= length(path_lengths))
      push!(path_lengths, length(path))
      for j in path[(path_lengths[end-1]+1):path_lengths[end]]
        append!(path, children === nothing ? findall(network.internal[j, :]) : children[j])
      end
    end
    if include_id == false
      popfirst!(path)
    end
  else
    path = nothing
  end
  @logmsg LogLevel(-5000) "Transmission pathway from Individual $id: $path"
  return path
end


function _pathway_from(
  id::Nothing,
  network::TransmissionNetwork;
  depth::Real=Inf,
  include_id::Bool=true,
  children=nothing)

  path = Union{Nothing, Int64}[nothing]
  append!(path, findall(network.external))
  path_lengths = [0; 1]
  while (length(path) > path_lengths[end]) & (depth >= length(path_lengths)-1)
    push!(path_lengths, length(path))
    for j in path[(path_lengths[end-1]+1):path_lengths[end]]
      append!(path, children === nothing ? findall(network.internal[j, :]) : children[j])
    end
  end
  if include_id == false
    popfirst!(path)
  end
  @logmsg LogLevel(-5000) "Transmission pathway from external source: $path"
  return path
end

function _pathway_to(
  id::Int64,
  network::TransmissionNetwork;
  depth::Real=Inf,
  include_id::Bool=true)

  local path
  if network.external[id] || _source(id, network) !== nothing
    path = Union{Nothing, Int64}[id]
    next_id = _source(id, network)
    while (length(path) < depth) && (next_id !== nothing)
      push!(path, next_id)
      next_id = _source(path[end], network)
    end
    push!(path, next_id)
    if include_id == false
      popfirst!(path)
    end
  else
    path = nothing
  end
  @logmsg LogLevel(-5000) "Transmission pathway to Individual $id: $path"
  return path
end

function _source(id::Int64, network::TransmissionNetwork)
  for k in nzrange(network.internal, id)
    if nonzeros(network.internal)[k]
      return rowvals(network.internal)[k]
    end
  end
  return nothing
end
