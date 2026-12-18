function check_generated_tree(tree, leaves, expected_leaves, expected_branches)
  @test leaves == expected_leaves
  @test sort(findleaves(tree)) == sort(Int[id for id in expected_leaves if id !== nothing])
  @test findroots(tree) == [1]
  @test length(tree.nodes) == length(expected_branches) + 1
  @test length(tree.branches) == length(expected_branches)
  for (parent, child, branch_length) in expected_branches
    @test parentnode(tree, child) == parent
    @test Pathogen.distance(tree, parent, child) == branch_length
  end
end

@testset "Contiguous tree construction agrees with PhyloTrees" begin
  reference, built = Tree(), Tree()
  addnode!(reference)
  addnode!(built)
  for i in 1:120
    parent, duration = mod1(17i + 3, i), (i % 7) / 8
    branch!(reference, parent, duration)
    Pathogen._append_tree_branch!(built, parent, duration)
  end
  @test keys(reference.nodes) == keys(built.nodes)
  @test reference.branches == built.branches
  for (id, node) in reference.nodes
    @test (node.in, node.out) == (built.nodes[id].in, built.nodes[id].out)
  end
end

@testset "Phylogenetic tree reconstruction" begin
  @testset "Branching before and after sampling the source" begin
    events = Events{SEI}([-Inf, 5.0, 9.0, 11.0, 7.0, 6.0],
                        [-Inf, 6.0, 10.0, 12.0, 8.0, 7.0])
    observations = [8.0, 13.0, 12.0, 14.0, 10.0, NaN]
    internal = falses(6, 6)
    internal[1, [2, 3, 4, 6]] .= true
    internal[2, 5] = true
    network = TransmissionNetwork([true, false, false, false, false, false], internal)
    tree, leaves = generate(Tree, events, observations, network)

    # Exposures give the branching dates. Person 1 is sampled between
    # exposures of 2 and 3 and person 5 is sampled before their source, 2.
    # The transmission to the unsampled person 6 contributes no branch.
    check_generated_tree(tree, leaves, [6, 11, 10, 12, 8, nothing], [
      (1, 2, 0.0),   # Initial infection
      (2, 3, 0.0),   # Exposure of 2
      (3, 4, 2.0),   # Exposure of 5
      (3, 5, 3.0),   # Sampling event for 1
      (5, 6, 0.0),   # Sample from 1
      (5, 7, 1.0),   # Exposure of 3
      (4, 8, 3.0),   # Sample from 5
      (7, 9, 2.0),   # Exposure of 4
      (7, 10, 3.0),  # Sample from 3
      (4, 11, 6.0),  # Sample from 2
      (9, 12, 3.0),  # Sample from 4
    ])
  end

  @testset "Simultaneous recipients share the preceding source node" begin
    events = Events{SI}([-Inf, 2.0, 2.0, 4.0])
    observations = [3.0, 5.0, 5.0, 4.0]
    internal = falses(4, 4)
    internal[1, 2:4] .= true
    network = TransmissionNetwork([true, false, false, false], internal)
    tree, leaves = generate(Tree, events, observations, network)

    # The source's sample follows the first recipient among the tied pair.
    # Person 4 is sampled at their own infection time.
    check_generated_tree(tree, leaves, [6, 9, 10, 8], [
      (1, 2, 0.0),
      (2, 3, 0.0),
      (2, 4, 0.0),
      (3, 5, 1.0),
      (5, 6, 0.0),
      (5, 7, 1.0),
      (7, 8, 0.0),
      (3, 9, 3.0),
      (4, 10, 3.0),
    ])

    # Delaying the source's sample gives the next recipient the same
    # choice between the tied predecessors.
    tree, leaves = generate(Tree, events, [6.0, 5.0, 5.0, 4.0], network)
    check_generated_tree(tree, leaves, [9, 7, 8, 6], [
      (1, 2, 0.0),
      (2, 3, 0.0),
      (2, 4, 0.0),
      (3, 5, 2.0),
      (5, 6, 0.0),
      (3, 7, 3.0),
      (4, 8, 3.0),
      (5, 9, 2.0),
    ])
  end

  @testset "Unobserved initial source with sampled descendants" begin
    events = Events{SI}([-Inf, 2.0, 4.0, 3.0, NaN])
    sequences = Union{Nothing, RNASeq}[nothing, RNASeq("AC"), RNASeq("AG"), nothing, nothing]
    observations = EventObservations{SI}([NaN, 6.0, 5.0, NaN, NaN], sequences)
    internal = falses(5, 5)
    internal[1, 2:4] .= true
    network = TransmissionNetwork([true, false, false, false, false], internal)
    tree, leaves = generate(Tree, events, observations, network)

    check_generated_tree(tree, leaves, [nothing, 6, 5, nothing, nothing], [
      (1, 2, 0.0),
      (2, 3, 0.0),
      (3, 4, 2.0),
      (4, 5, 1.0),
      (3, 6, 4.0),
    ])

    # The two samples have a path length of 7. Under stationary JC69,
    # their joint probability is 1/4 times the transition probability
    # along that path. There is one matching site and one differing site.
    rate = 0.3
    decay = exp(-rate * 7.0)
    expected = log((0.25 + 0.75 * decay) / 4) + log((0.25 - 0.25 * decay) / 4)
    data = NodeRNA(leaves[2] => sequences[2], leaves[3] => sequences[3])
    @test Pathogen.PhyloModels.loglikelihood(tree, JC69(rate), data) ≈ expected
  end

  @testset "The fallback clock origin uses only dated samples" begin
    events = Events{SI}(fill(-Inf, 3))
    sequences = Union{Nothing,RNASeq}[nothing, RNASeq("A"), RNASeq("C")]
    obs = EventObservations{SI}([1.0,2.0,3.0], sequences)
    network = TransmissionNetwork(trues(3), falses(3,3))
    tree, leaves = generate(Tree, events, obs, network)
    @test leaves[1] === nothing
    @test Pathogen.distance(tree, leaves[2]) == 0.0
    @test Pathogen.distance(tree, leaves[3]) == 1.0
  end

  @testset "Wholly unsampled initial lineage is pruned" begin
    events = Events{SEI}([-Inf, -Inf, 2.0], [NaN, -Inf, 3.0])
    sequences = Union{Nothing,RNASeq}[nothing, RNASeq("AC"), RNASeq("AG")]
    observations = EventObservations{SEI}([NaN, -Inf, 4.0], sequences)
    internal = falses(3, 3)
    internal[2, 3] = true
    network = TransmissionNetwork([true, true, false], internal)
    tree, leaves = generate(Tree, events, observations, network)
    # Prune person 1 and retain person 2's sample at -Inf and sampled descendant.
    check_generated_tree(tree, leaves, [nothing, 4, 6], [
      (1, 2, 0.0),
      (2, 3, 0.0),
      (3, 4, 0.0),
      (3, 5, 0.0),
      (5, 6, 2.0),
    ])
    @test sort(findleaves(tree)) == [4, 6]
  end
end

@testset "Source sample simultaneous with transmission" begin
  events = Events{SI}([-Inf, 2.0, 4.0])
  sequences = RNASeq.(["A", "C", "G"])
  observations = EventObservations{SI}([4.0, 5.0, 7.0], sequences)
  internal = falses(3, 3)
  internal[1, 2:3] .= true
  network = TransmissionNetwork([true, false, false], internal)
  tree, leaves = generate(Tree, events, observations, network)

  @test findroots(tree) == [1]
  @test sort(findleaves(tree)) == sort(leaves)
  @test Pathogen.distance.(Ref(tree), leaves) == [2.0, 3.0, 5.0]

  # The source is sampled on the transmitting lineage at time 4.
  # There is no time for a substitution between those two events.
  prior_transmission = parentnode(tree, leaves[2])
  transmission = parentnode(tree, leaves[3])
  sampling = parentnode(tree, leaves[1])
  @test Pathogen.distance(tree, sampling, leaves[1]) == 0.0
  @test sampling == transmission || parentnode(tree, sampling) == transmission
  @test parentnode(tree, transmission) == prior_transmission
  @test Pathogen.distance(tree, transmission, leaves[1]) == 0.0
  @test Pathogen.distance(tree, prior_transmission, transmission) == 2.0

  # Sum over the four bases at the shared ancestral node.
  rate = 0.3
  transition(t, from, to) = 0.25 + (from == to ? 0.75 : -0.25) * exp(-rate * t)
  expected = log(sum(transition(2.0, b, 'A') * transition(3.0, b, 'C') *
                     transition(3.0, 'A', 'G') for b in ('A', 'C', 'G', 'U')) / 4)
  data = NodeRNA(leaves[i] => sequences[i] for i in eachindex(leaves))
  @test Pathogen.PhyloModels.loglikelihood(tree, JC69(rate), data) ≈ expected
end

@testset "A one-pass source traversal stops on cycles" begin
  cycle = TransmissionNetwork(falses(2), Bool[0 1; 1 0])
  @test_throws ArgumentError Pathogen._pathway_from(1, cycle)
  @test_throws ArgumentError Pathogen._pathway_to(1, cycle)
  chain = TransmissionNetwork([true, false], Bool[0 1; 0 0])
  @test Pathogen._pathway_from(nothing, chain) == [nothing, 1, 2]
  @test Pathogen._pathway_from(1, chain; depth=1, include_id=false) == [2]
  @test Pathogen._pathway_to(2, chain) == [2, 1, nothing]
end
