using StableRNGs

@testset "Competing exits, parallel causes and absorbing states" begin
  states = [:susceptible, :latent, :mild, :severe, :isolated, :recovered,
            :protected, :ward, :released]
  edges = [Transition(:first, :susceptible, :latent; acquisition=true),
           Transition(:second, :susceptible, :latent; acquisition=true),
           Transition(:mild, :latent, :mild), Transition(:severe, :latent, :severe),
           Transition(:clear, :mild, :susceptible), Transition(:admit, :severe, :ward)]
  rates = (first=0.5, second=1.5, mild=2.0, severe=1.0, clear=4.0, admit=5.0)
  population = Population(DataFrame(id=[1]))
  g = DiseaseGraph(states, edges; infectious=[:mild, :severe])
  m = EpidemicModel(ContinuousTimeILM, g, population, [:susceptible], (0, 3), rates)
  h = History(g, m.initial, m.window, [Occurrence(1, 1, :first, 0.25),
                                     Occurrence(2, 1, :mild, 1.0),
                                     Occurrence(3, 1, :clear, 1.5),
                                     Occurrence(4, 1, :second, 2.0)])
  expected = log(0.5 * 2 * 4 * 1.5) - 2*0.25 - 3*0.75 - 4*0.5 - 2*0.5 - 3*1.0
  @test sum(replay(m, h)) ≈ expected
  @test sum(replay(m, retime(h, 1, 0.5))) ≈ expected + 0.25
  @test sum(replay(m, History(g, m.initial, m.window))) == -6.0
  reversed = DiseaseGraph(reverse(states), reverse(edges); infectious=[:mild, :severe])
  reordered = EpidemicModel(ContinuousTimeILM, reversed, population, m.initial, m.window, rates)
  @test sum(replay(reordered, h)) ≈ expected
  @test_throws ArgumentError EpidemicModel(TNILM, g, population, m.initial, m.window, rates)
  @test_throws ArgumentError EpidemicModel(PhyloILM, g, population, m.initial, m.window, rates)
  @test_throws ArgumentError EpidemicModel(ContinuousTimeILM, g, population, m.initial, m.window,
                                           (first=0.5,))
  # This fixture needs a nonempty path for the nmax check below.
  sim = simulate!(StableRNG(41), Simulation(m))
  @test sim.sources === nothing
  @test isfinite(sum(replay(m, sim.history)))
  @test sum(replay(m, sim.history)) ≈ sum(replay(reordered, sim.history))
  @test length(sim.history) > 0
  @test length(summary(sim.history).state) == 9
  @test length(Pathogen.RecipesBase.apply_recipe(Dict{Symbol,Any}(), sim.history)) == 9
  original = sim.history
  @test_throws ArgumentError simulate!(StableRNG(41), sim; nmax=0)
  @test sim.history === original
  @test_throws ArgumentError observe(MersenneTwister(1), Simulation(m), VisitSchedule([(1, 1)]))
  visits = VisitSchedule([(1, 1), (1, 3)]; positive_states=[:mild, :severe], sensitivity=0.9)
  obs = observe(MersenneTwister(18), sim, visits)
  @test obs.model === m
  @test isfinite(replay(m, sim.history; law=visits, data=obs.data).observation)
end

@testset "A zero hazard can restart at a change point" begin
  g = DiseaseGraph(SI)
  population = Population(DataFrame(id=[1]))
  rates = (infection=(p, pop, i, states, period) -> period == 1 ? 0.0 : 8.0,)
  m = EpidemicModel(ContinuousTimeILM, g, population, [:S], (0.0, 10.0), rates; changes=[2.0])
  h = History(g, [:S], m.window, [Occurrence(1, 1, :infection, 2.0)])
  @test sum(replay(m, h)) == log(8.0)
  @test sum(replay(m, retime(h, 1, 1.9))) == -Inf
  @test sum(replay(m, History(g, [:S], m.window))) == -64.0
  sim = simulate!(StableRNG(32), Simulation(m))
  @test length(sim.history) == 1
  @test first(sim.history).time > 2.0
  @test sum(replay(m, sim.history)) ≈ log(8.0) - 8 * (first(sim.history).time - 2)
  for points in ([2.0, 1.0], [1.0, 1.0], [NaN], [0.0], [10.0])
    @test_throws ArgumentError EpidemicModel(ContinuousTimeILM, g, population, [:S], m.window,
                                             rates; changes=points)
  end
  for value in (NaN, Inf, -0.1)
    @test_throws DomainError EpidemicModel(ContinuousTimeILM, g, population, [:S], m.window,
                                             (infection=value,))
  end
  stopped = EpidemicModel(ContinuousTimeILM, DiseaseGraph([:still], Transition[]), population,
                           [:still], m.window, NamedTuple())
  @test isempty(simulate!(MersenneTwister(8), Simulation(stopped)).history.events)
end

@testset "Source priors and a latent initial case" begin
  g = DiseaseGraph(SEIR)
  pop = Population(DataFrame(id=[1, 2]))
  rates = (exposure=SourceRates(1.0, [0.0 2.0; 0.0 0.0]), infection=1.0, removal=0.5)
  prior = TNPrior([1.0, 0.5], [0.0 0.25; 1.0 0.0])
  m = EpidemicModel(TNILM, g, pop, [:E, :S], (0, 4), rates; tnprior=prior)
  h = History(g, m.initial, m.window, [Occurrence(3, 1, :infection, 1), Occurrence(5, 2, :exposure, 2)])
  links = [EpisodeLink(Episode(2, 5), Episode(1, 0))]
  @test replay(m, h; sources=links).source ≈ log(0.5)
  @test replay(m, retime(h, 3, 3); sources=links).source == -Inf
  @test replay(m, h; sources=[links; links]).source == -Inf
  @test replay(m, h; sources=EpisodeLink[]).source == -Inf
  @test_throws ArgumentError replay(m, h)
  @test_throws ArgumentError EpidemicModel(ContinuousTimeILM, g, pop, m.initial, m.window,
                                           rates; tnprior=prior)
  unsupported = EpidemicModel(TNILM, g, pop, m.initial, m.window, rates;
                              tnprior=TNPrior(zeros(2), zeros(2, 2)))
  @test replay(unsupported, h; sources=links).source == -Inf
  @test_throws ArgumentError sample_sources(unsupported, h)
  sim = simulate!(MersenneTwister(145), Simulation(m))
  @test isfinite(sum(replay(m, sim.history; sources=sim.sources)))
  @test length(sim.sources) == length(collect(acquisitions(sim.history)))
end

@testset "Represent a network by person only when lossless" begin
  g = DiseaseGraph(:SIS)
  h = History(g, [:S, :S], (0, 5), [Occurrence(1, 1, :acquire, 1),
                                     Occurrence(2, 2, :acquire, 2),
                                     Occurrence(3, 1, :recover, 3)])
  a, b = Episode(1, 1), Episode(2, 2)
  links = [EpisodeLink(a, nothing), EpisodeLink(b, a)]
  view = TransmissionNetwork(h, links)
  @test view.external == [true, false]
  @test view.internal == Bool[0 1; 0 0]
  @test_throws ArgumentError TransmissionNetwork(h, [links[1]])
  @test_throws ArgumentError TransmissionNetwork(retime(h, 1, 2.5), links)
  h2 = History(g, h.initial, h.window, [h.events; Occurrence(4, 1, :acquire, 4)])
  @test_throws ArgumentError TransmissionNetwork(h2, [links; EpisodeLink(Episode(1, 4), b)])
  seir = History(DiseaseGraph(SEIR), [:E, :R, :I, :S], (0, 1))
  @test TransmissionNetwork(seir, EpisodeLink[]).external == [true, true, true, false]
end
