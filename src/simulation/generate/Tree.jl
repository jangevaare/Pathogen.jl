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

# Propagate the latest descendant observation from leaves towards roots. This
# replaces constructing a separate list of all descendants for every person.
function _significant_transmissions(event_times, network::TransmissionNetwork, children)
  n = individuals(network)
  # A sample recorded at -Inf still makes its ancestral lineage observable.
  has_sample = [!isnan(event_times[i, 2]) for i in 1:n]
  latest = [has_sample[i] ? event_times[i, 2] : -Inf for i in 1:n]
  pending = length.(children)
  ready = findall(iszero, pending)
  processed = 0
  while !isempty(ready)
    child = pop!(ready)
    processed += 1
    parent = _source(child, network)
    if parent !== nothing
      latest[parent] = max(latest[parent], latest[child])
      has_sample[parent] |= has_sample[child]
      pending[parent] -= 1
      pending[parent] == 0 && push!(ready, parent)
    end
  end
  processed == n || throw(ArgumentError("Transmission network contains a cycle"))
  return [has_sample[i] && (event_times[i, 1] == -Inf ||
          ((network.external[i] || _source(i, network) !== nothing) && latest[i] >= event_times[i, 1]))
          for i in 1:n]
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

# Initial states use -Inf and missing events use NaN. A tree can contain
# only these entries, so reducing a filtered vector of times can fail.
function _tree_start_time(events::Events, observations)
  dated = filter(isfinite, convert(Matrix{Float64}, events))
  isempty(dated) || return minimum(dated)
  observed = filter(isfinite, observations)
  return isempty(observed) ? 0.0 : minimum(observed)
end

# A tree built here starts at node 1 and only grows. The public branch!
# also supports trees with gaps in their IDs and scans both dictionaries
# for their largest keys. Here the lengths already give the next IDs.
function _append_tree_branch!(tree::Tree, source::Int, branch_length::Float64)
  target, edge = length(tree.nodes) + 1, length(tree.branches) + 1
  parent = tree.nodes[source]
  branch = Base.valtype(typeof(tree.branches))(source, target, branch_length)
  child = Base.valtype(typeof(tree.nodes))()
  push!(parent.out, edge)
  push!(child.in, edge)
  tree.nodes[target] = child
  tree.branches[edge] = branch
  return tree
end

# Children are already in population order. Keep the first on a tie, as
# argmax would, without materializing a vector of preceding transmissions.
function _last_transmission(children, significant, dates, time, include_equal)
  latest = nothing
  for id in children
    significant[id] || continue
    t = dates[id, 1]
    if (t < time || (include_equal && t == time)) && (latest === nothing || t > dates[latest, 1])
      latest = id
    end
  end
  return latest
end

function generate(
  ::Type{Tree},
  events::Events{S},
  obs::Vector{Float64},
  network::TransmissionNetwork) where {
  S <: DiseaseStateSequence}

  if length(obs) != individuals(events)
    throw(ErrorException("Infection observation vector does not match number of individuals in population"))
  end

  # Initialization
  expos = 0
  tree = Tree()
  # At most one acquisition node, an observation and its leaf per person.
  sizehint!(tree.nodes, 3 * length(obs) + 1)
  sizehint!(tree.branches, 3 * length(obs))
  addnode!(tree) # Root/MRCA node
  local event_times
  local parent_node
  local branch_length

  if State_E in S
    event_times = [events.exposure obs]
  else
    event_times = [events.infection obs]
  end
  event_nodes = Array{Union{Nothing, Int64}, 2}(fill(nothing, size(event_times)))
  event_order = sortperm(event_times[:])
  event_lookup = CartesianIndices(size(event_times))
  @logmsg LogLevel(-5000) "event_nodes, event_order, and event_lookup created" ArraySize = size(event_times)

  children = _children(network)
  significant_transmissions = _significant_transmissions(event_times, network, children)
  @logmsg LogLevel(-5000) "Significant transmitters" significant_transmissions

  start_time = _tree_start_time(events, obs)

  # Iterate through all events to build tree
  for i = eachindex(event_order)

    event_time = event_times[event_order[i]]

    # Stop when no remaining valid event times
    isnan(event_time) && break

    # Determine the individual and event type
    event_individual, event_type = Tuple(event_lookup[event_order[i]])

    @debug "Building phylogenetic tree..." Event = i Individual = event_individual Type = event_type == 1 ? "Transmission" : "Observation" Time = event_time Index = event_order[i]

    # For purposes of tree generation, replace -Inf times (initial condition coding) with start_time
    if event_time == -Inf
      @logmsg LogLevel(-5000) "Setting -Inf event time to $(start_time)"
      event_time = start_time
    end

    # For transmission events...
    if event_type == 1

      # Add transmission event to tree only if it is significant
      if significant_transmissions[event_individual]

        # For significant external transmission events...
        if network.external[event_individual]
          @logmsg LogLevel(-5000) "Event $i is a significant external transmission"
          parent_node = 1
          expos += 1
          if expos > 1
            @warn "Current support is intended for a single initial event with no external exposures" ExternalExposures = expos
          end
          branch_length = event_time - start_time
          @logmsg LogLevel(-5000) "Set parent node to the root" ParentNode = parent_node BranchLength = branch_length
          _append_tree_branch!(tree, parent_node, branch_length)

          # Record tree and node ID
          event_nodes[event_order[i]] = length(tree.nodes)

        # For other significant transmission events...
        else

          # Determine source of transmission
          source = _source(event_individual, network)

          # If initial condition, no source
          if source === nothing
            @warn "Shouldn't be!"

          # Previous significant transmissions from this source of transmission
          else
            @logmsg LogLevel(-5000) "Event $i is a significant internal transmission" Source = source
            prior = _last_transmission(children[source], significant_transmissions,
                                       event_times, event_time, false)
            sampled = event_times[source, 2]
            # At a tie the transmission precedes the sample in event_order.
            # Only earlier samples have an existing observation node.
            if sampled < event_time && (prior === nothing || sampled > event_times[prior, 1])
              parent_node = parentnode(tree, event_nodes[source, 2])
              branch_length = event_time - max(sampled, start_time)
            elseif prior !== nothing
              parent_node = event_nodes[prior, 1]
              branch_length = event_time - event_times[prior, 1]
            else
              parent_node = event_nodes[source, 1]
              branch_length = event_time - max(event_times[source, 1], start_time)
            end
            # Add branch and node
            @logmsg LogLevel(-5000) "branch! information" Individual = event_individual Source = source ParentNode = parent_node Node = length(tree.nodes) + 1 BranchLength = branch_length
            _append_tree_branch!(tree, parent_node, branch_length)

            # Record node id
            event_nodes[event_order[i]] = length(tree.nodes)
          end
        end
      else
        @logmsg LogLevel(-5000) "Event $i is an insignificant transmission"
      end

    # Infection observation event
    elseif event_type == 2
      # A simultaneous sample is on the transmitting lineage, with zero
      # additional branch length. Compare raw dates so an initial sample
      # marked -Inf cannot refer to the as-yet unprocessed first finite event.
      parent_id = _last_transmission(children[event_individual], significant_transmissions,
                                     event_times, event_times[event_individual, 2], true)
      if parent_id !== nothing
        parent_node = event_nodes[parent_id, 1]
        branch_length = event_time - event_times[parent_id, 1]
      else
        # Individual has not transmitted to others prior to being observed as infected
        @logmsg LogLevel(-5000) "Individual $event_individual has not transmitted to others prior to their detection"
        parent_node = event_nodes[event_individual, 1]
        branch_length = event_time - max(event_times[event_individual, 1], start_time)
      end

      if any(child -> event_times[child, 1] >= event_time && significant_transmissions[child], children[event_individual])
        # Individual goes on to have significant transmissions
        # Internal node for observation
        @logmsg LogLevel(-5000) "Individual $event_individual has significant future transmissions, add internal node for observation" ParentNode = parent_node BranchLength = branch_length
        _append_tree_branch!(tree, parent_node, branch_length)
        # Add zero-length branch so observation event will be a leaf node
        @logmsg LogLevel(-5000) "Add a zero length branch to ensure observation of individual $event_individual is a leaf node" ParentNode = length(tree.nodes) BranchLength = 0.0
        _append_tree_branch!(tree, length(tree.nodes), 0.0)

      else
        # Individual does not go one to have any significant transmissions
        # so will surely be a leaf node
        @logmsg LogLevel(-5000) "Individual $event_individual does not have significant future transmissions - their infection observation represents a leaf node" ParentNode = parent_node BranchLength = branch_length
        _append_tree_branch!(tree, parent_node, branch_length)
      end
      # Record leaf node id
      event_nodes[event_order[i]] = length(tree.nodes)
    end
  end
  return tree, event_nodes[:,2]
end

function generate(
  ::Type{Tree},
  events::Events{S},
  obs::EventObservations{S, M},
  network::TransmissionNetwork) where {
  S <: DiseaseStateSequence,
  M <:AbstractILM}
  obs.seq === nothing && return generate(Tree, events, obs.infection, network)
  # An onset report can be present without a sequence. It still informs
  # the epidemic, but only sampled people contribute leaves to the tree.
  dates = copy(obs.infection)
  for i in eachindex(dates)
    if obs.seq[i] === nothing
      dates[i] = NaN
    elseif isnan(dates[i])
      throw(ArgumentError("A sequence needs a sample date for individual $i"))
    end
  end
  return generate(Tree, events, dates, network)
end
