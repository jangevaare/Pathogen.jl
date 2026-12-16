using SparseArrays

@testset "Per-draw transmission network statistics" begin
  # Two branches originate at 6. The separate cluster starts at 3, 7 is an
  # infected isolate, and 2 never acquired infection.
  internal = sparse([6, 6, 1, 3, 2], [1, 4, 5, 8, 3],
                    [true, true, true, true, false], 8, 8)
  external = [false, false, true, false, false, true, true, false]
  network = TransmissionNetwork(external, internal)
  events = Events{SI}([1.0, NaN, 0.5, 2.0, 3.0, -Inf, 1.4, 2.5])
  @test nnz(network.internal) == 5
  @test network_statistics(network, events) ==
    (population_size=8, infected_count=7, initial_count=1, external_source_count=2,
     largest_cluster_size=4, max_secondary_cases=2)

  # A flagged outside introduction and an initial case stay separate.
  no_edges = TransmissionNetwork(.!isnan.(events.infection), spzeros(Bool, 8, 8))
  @test network_statistics(no_edges, events) ==
    (population_size=8, infected_count=7, initial_count=1, external_source_count=6,
     largest_cluster_size=1, max_secondary_cases=0)
  for n in (0, 8)
    @test network_statistics(TransmissionNetwork(n), Events{SI}(n)) ==
      (population_size=n, infected_count=0, initial_count=0, external_source_count=0,
       largest_cluster_size=0, max_secondary_cases=0)
  end
  @test_throws DimensionMismatch network_statistics(no_edges, Events{SI}(7))

  inconsistent = copy(network)
  inconsistent.internal[2, 7] = true
  @test_throws ArgumentError network_statistics(inconsistent, events)
end

@testset "Acquisition at exposure in SEIR" begin
  # Person 1 is initially infectious, 2 starts exposed, and 3 is exposed
  # from outside during follow-up without yet becoming infectious.
  network = TransmissionNetwork([State_I, State_E, State_S, State_S])
  network.external[3] = true
  events = Events{SEIR}([-Inf, -Inf, 2.0, 1.0], [-Inf, 3.0, NaN, NaN], fill(NaN, 4))
  network.internal[1, 4] = true
  @test network_statistics(network, events) ==
    (population_size=4, infected_count=4, initial_count=2, external_source_count=1,
     largest_cluster_size=2, max_secondary_cases=1)
end

@testset "Draw statistics before pooling edges" begin
  external = [true, false, false]
  abc = TransmissionNetwork(external, sparse([1, 2], [2, 3], trues(2), 3, 3))
  acb = TransmissionNetwork(external, sparse([1, 3], [3, 2], trues(2), 3, 3))
  abc_events = Events{SI}([-Inf, 1.0, 2.0])
  acb_events = Events{SI}([-Inf, 2.0, 1.0])
  for (network, events) in ((abc, abc_events), (acb, acb_events))
    @test network_statistics(network, events).largest_cluster_size == 3
    @test network_statistics(network, events).max_secondary_cases == 1
    @test !(network.internal[2, 3] && network.internal[3, 2])
  end
  posterior = TNDistribution([abc, acb])
  @test posterior.internal[2, 3] == posterior.internal[3, 2] == 0.5
  edge_union = posterior.internal .> 0
  @test edge_union[2, 3] && edge_union[3, 2]
  @test sum(edge_union[1, :]) == 2
  @test !applicable(network_statistics, posterior, abc_events)
end
