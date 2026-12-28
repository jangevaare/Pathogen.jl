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

@testset "A one-pass source traversal stops on cycles" begin
  cycle = TransmissionNetwork(falses(2), Bool[0 1; 1 0])
  @test_throws ArgumentError Pathogen._pathway_from(1, cycle)
  @test_throws ArgumentError Pathogen._pathway_to(1, cycle)
  chain = TransmissionNetwork([true, false], Bool[0 1; 0 0])
  @test Pathogen._pathway_from(nothing, chain) == [nothing, 1, 2]
  @test Pathogen._pathway_from(1, chain; depth=1, include_id=false) == [2]
  @test Pathogen._pathway_to(2, chain) == [2, 1, nothing]
end
