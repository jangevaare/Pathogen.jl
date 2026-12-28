using Serialization

# A restart must also work between saved draws. The last retained history
# can predate the current state, the random stream and the adaptation clock.
function restart_from_disk(fit)
  mktemp() do _, checkpoint
    serialize(checkpoint, fit)
    seekstart(checkpoint)
    return deserialize(checkpoint)
  end
end

@testset "Restart between the retained draws on a graph" begin
  population = Population(DataFrame(id=1:2))
  for family in (ILM, TNILM)
    model = EpidemicModel(family, SIR, population, [:I, :S], (0, 4),
                           (infection=SourceRates(0.2, ones(2, 2)), removal=0.25))
    sim = simulate!(StableRNG(313), Simulation(model))
    @test sim isa Simulation{DiseaseGraph,family}
    fit = MCMC(model)
    @test fit isa MCMC{DiseaseGraph,family}
    start!(StableRNG(345), fit, 2)
    whole = deepcopy(fit)
    iterate!(fit, 4; save_every=0)
    fit = restart_from_disk(fit)
    iterate!(fit, 6; save_every=3, distributed=true)
    iterate!(whole, 10)
    for (mc, other) in zip(fit.markov_chains, whole.markov_chains)
      @test mc isa MarkovChain{DiseaseGraph,family}
      @test mc.saved_sweeps == [0, 6, 9]
      @test mc.log_posterior == other.log_posterior[[1, 7, 10]]
      @test mc.current.history.events == other.current.history.events
      @test mc.current.sources == other.current.sources
      @test mc.current.score == other.current.score
      @test mc.current.parameters == other.current.parameters
      @test rand(copy(mc.chain_rng)) == rand(copy(other.chain_rng))
      @test sum(replay(fit, mc)) ≈ last(mc.log_posterior)
      @test isempty(Pathogen._checkpoint(mc).draws)
    end
    @test history_draws(fit, 1; burnin=1).sweep == [6, 9, 6, 9]
    @test_throws ArgumentError iterate!(fit, 1; save_every=-1)
  end
end
