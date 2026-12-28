@testset "A declared graph and a preset use the same moves and target" begin
  custom = DiseaseGraph([:R, :I, :S], [Transition(:removal, :I, :R),
                        Transition(:infection, :S, :I; acquisition=true)]; infectious=[:I])
  pop, initial = Population(DataFrame(id=1:3)), [:I, :S, :S]
  rates = (infection=SourceRates(0.2, [0.0 1 2; 0 0 3; 1 2 0]), removal=0.25)
  sequence = GeneticData(JC69(0.25), [SequenceSample(4, 2, 2.5, RNASeq("GA")),
                         SequenceSample(2, 3, 2.5, RNASeq("GU"))])
  events = [Event(11, 2, :infection, 1.0), Event(12, 3, :infection, 2.0),
            Event(5, 1, :removal, 3.0)]
  for family in (ILM, TNILM, PhyloILM)
    genetics = family === PhyloILM ? sequence : nothing
    links = family === ILM ? nothing : [Transmission(EpisodeID(2, 11), EpisodeID(1, 0)),
                                       Transmission(EpisodeID(3, 12), EpisodeID(2, 11))]
    function paired(g)
      model = EpidemicModel(family, g, pop, initial, (0, 4), rates; genetics=genetics)
      h = History(g, initial, model.window, events)
      reference = replay(model, h; sources=links)
      @test isfinite(sum(reference))
      @test reference ≈ replay(model, h; sources=links, incremental=true)
      probs = family === PhyloILM ? source_probabilities(model, h; sources=links) :
                                   source_probabilities(model, h)
      fit = MCMC(model)
      start!(StableRNG(8), fit; history=h, sources=links)
      linked = family === ILM ? WithSources(LinkedShift(0.2)) : LinkedShift(0.2)
      iterate!(fit, 3; moves=(EventTimeGibbs(), linked))
      draws = first(fit.markov_chains).draws
      @test all(d -> d.score ≈ replay(fit, d), draws)
      return reference, probs
    end
    score, probs = paired(DiseaseGraph(SIR))
    reordered, weights = paired(custom)
    @test score ≈ reordered
    @test probs == weights
  end
end
