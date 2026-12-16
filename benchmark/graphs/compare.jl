using Graphs, Pathogen, Random, SparseArrays, Statistics

function synthetic_draw(rng, n)
  acquired = randperm(rng, n)[1:n÷2]
  times = fill(NaN, n)
  external = falses(n)
  sources = Int[]
  recipients = Int[]
  for (order, id) in enumerate(acquired)
    if order <= 2
      times[id] = -Inf
      external[id] = true
    else
      times[id] = Float64(order)
      if rand(rng) < 0.04
        external[id] = true
      else
        push!(sources, acquired[rand(rng, 1:order-1)])
        push!(recipients, id)
      end
    end
  end
  network = TransmissionNetwork(external, sparse(sources, recipients, trues(length(sources)), n, n))
  return network, Events{SI}(times)
end

function graph_statistics(graph, external, events)
  times = events.infection
  is_acquired = isfinite.(times) .| (times .== -Inf)
  initial_count = count(==(-Inf), times)
  external_source_count = count(id -> external[id] && isfinite(times[id]), eachindex(times))
  largest_cluster_size = 0
  for component in weakly_connected_components(graph)
    largest_cluster_size = max(largest_cluster_size, count(id -> is_acquired[id], component))
  end
  max_secondary_cases = maximum(id -> length(outneighbors(graph, id)), vertices(graph))
  return (population_size=length(times), infected_count=count(is_acquired),
          initial_count=initial_count, external_source_count=external_source_count,
          largest_cluster_size=largest_cluster_size, max_secondary_cases=max_secondary_cases)
end

# Sum neighbor IDs and count visits so both timing paths must read the neighbors.
function sparse_incoming(matrix, queries)
  count = total = 0
  rows, values = rowvals(matrix), nonzeros(matrix)
  for id in queries, position in nzrange(matrix, id)
    values[position] || continue
    count += 1
    total += rows[position]
  end
  return count, total
end

function sparse_outgoing(matrix, queries)
  count = total = 0
  rows, values = rowvals(matrix), nonzeros(matrix)
  for id in queries, col in axes(matrix, 2), position in nzrange(matrix, col)
    values[position] && rows[position] == id || continue
    count += 1
    total += col
  end
  return count, total
end

function graph_neighbors(neighbors, graph, queries)
  count = total = 0
  for id in queries, neighbor in neighbors(graph, id)
    count += 1
    total += neighbor
  end
  return count, total
end

function batch!(outputs, f, inputs)
  for repeat in axes(outputs, 2), (id, input) in enumerate(inputs)
    outputs[id, repeat] = f(input)
  end
  return outputs
end

function measure(f, inputs, repetitions)
  outputs = Matrix{typeof(f(first(inputs)))}(undef, length(inputs), repetitions)
  batch!(outputs, f, inputs)
  GC.gc()
  measurements = [@timed(batch!(outputs, f, inputs)) for _ in 1:9]
  return (microseconds=round(median(result.time for result in measurements) * 1e6 / length(outputs); digits=3),
          bytes=round(Int, median(result.bytes for result in measurements) / length(outputs)))
end

function compare(n)
  rng = MersenneTwister(568)
  draws = map(1:8) do _
    network, events = synthetic_draw(rng, n)
    internal = network.internal
    graph = SimpleDiGraph(internal)
    transposed = copy(transpose(internal))
    queries = randperm(rng, n)[1:16]
    @assert nv(graph) == n
    @assert network_statistics(network, events) == graph_statistics(graph, network.external, events)
    @assert sparse_incoming(internal, queries) == graph_neighbors(inneighbors, graph, queries)
    @assert sparse_outgoing(internal, queries) == graph_neighbors(outneighbors, graph, queries)
    @assert sparse_incoming(transposed, queries) == graph_neighbors(outneighbors, graph, queries)
    (; network, events, internal, graph, transposed, queries)
  end
  println("Population ", n, " / median internal edges ", median(ne(draw.graph) for draw in draws))
  for name in (:internal, :graph, :transposed)
    println("  Memory ", name, " = ", round(Int, median(Base.summarysize(getproperty(draw, name)) for draw in draws)), " bytes")
  end

  operations = (
    ("CSC to Graphs snapshot", draw -> SimpleDiGraph(draw.internal), 1),
    ("CSC to transposed CSC", draw -> copy(transpose(draw.internal)), 1),
    ("Incoming neighbors in CSC", draw -> sparse_incoming(draw.internal, draw.queries), 64),
    ("Incoming neighbors in snapshot", draw -> graph_neighbors(inneighbors, draw.graph, draw.queries), 64),
    ("Outgoing neighbors by CSC scan", draw -> sparse_outgoing(draw.internal, draw.queries), 1),
    ("Outgoing neighbors in transposed CSC", draw -> sparse_incoming(draw.transposed, draw.queries), 64),
    ("Outgoing neighbors in snapshot", draw -> graph_neighbors(outneighbors, draw.graph, draw.queries), 64),
    ("Pathogen summary", draw -> network_statistics(draw.network, draw.events), 1),
    ("Graphs summary with snapshot", draw -> graph_statistics(draw.graph, draw.network.external, draw.events), 1),
    ("Graphs summary including conversion",
     draw -> graph_statistics(SimpleDiGraph(draw.internal), draw.network.external, draw.events), 1),
  )
  for (name, operation, repetitions) in operations
    println("  ", name, " = ", measure(operation, draws, repetitions))
  end
end

println("Julia ", VERSION, " / Graphs ", pkgversion(Graphs), " / ", Threads.nthreads(), " Julia thread(s)")
println("Pathogen loaded from ", pathof(Pathogen))
for n in (100, 1000, 10000)
  compare(n)
end
