# A negative entry is a component root and stores its size. A positive entry
# points to another individual in the same component. Zero marks a non-case.
function _transmission_component!(components, id)
  while components[id] > 0
    parent = components[id]
    if components[parent] > 0
      components[id] = components[parent]
    end
    id = parent
  end
  return id
end

"""
    network_statistics(network::TransmissionNetwork, events::Events)

Summarize a realized transmission network and its paired event history.
Individuals keep their population indices, with `network.internal[source, recipient]`
marking a direct transmission. `population_size` includes every individual.
`infected_count` includes individuals whose acquisition time is finite or
`-Inf`. Acquisition is exposure in SEI and SEIR models and infection in SI
and SIR models. This includes individuals who were exposed and have yet to
become infectious.

`initial_count` counts acquisitions at `-Inf`. `external_source_count` counts
finite acquisitions with the external flag, which also flags initial cases
in Pathogen's network encoding.

`largest_cluster_size` counts cases in the largest weakly connected component
of the internal edges. Each acquired case without internal edges forms a
cluster of size one. Outside acquisitions have separate roots.
`max_secondary_cases` is the largest number of direct recipients of any case.
Both statistics are zero with zero cases.

Compute these statistics on individual draws before summarizing them across
a chain. The function reads the sparse transmission matrix directly and
expects both endpoints of each internal edge to have an acquisition time.
"""
function network_statistics(network::TransmissionNetwork, events::Events)
  n = individuals(network)
  individuals(events) == n ||
    throw(DimensionMismatch("Network and event history must have the same population size"))
  acquisitions = events.exposure === nothing ? events.infection : events.exposure
  components = zeros(Int, n)
  infected_count = 0
  initial_count = 0
  external_source_count = 0
  for id in eachindex(acquisitions)
    time = acquisitions[id]
    if time == -Inf
      initial_count += 1
    elseif isfinite(time)
      external_source_count += network.external[id]
    else
      continue
    end
    components[id] = -1
    infected_count += 1
  end

  secondary = zeros(Int, n)
  largest_cluster_size = Int(infected_count > 0)
  max_secondary_cases = 0
  internal = network.internal
  sources, values = rowvals(internal), nonzeros(internal)
  for recipient in axes(internal, 2), index in nzrange(internal, recipient)
    values[index] || continue
    source = sources[index]
    if components[source] == 0 || components[recipient] == 0
      throw(ArgumentError("Transmission $(source) → $(recipient) has an endpoint without an acquisition time"))
    end

    secondary[source] += 1
    max_secondary_cases = max(max_secondary_cases, secondary[source])

    a = _transmission_component!(components, source)
    b = _transmission_component!(components, recipient)
    a == b && continue
    if components[a] > components[b]
      a, b = b, a
    end
    components[a] += components[b]
    components[b] = a
    largest_cluster_size = max(largest_cluster_size, -components[a])
  end
  return (population_size=n, infected_count=infected_count, initial_count=initial_count,
          external_source_count=external_source_count, largest_cluster_size=largest_cluster_size,
          max_secondary_cases=max_secondary_cases)
end
