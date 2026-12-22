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
  m = EpidemicModel(ILM, g, population, [:susceptible], (0, 3), rates)
  h = History(g, m.initial, m.window, [Event(1, 1, :first, 0.25),
                                     Event(2, 1, :mild, 1.0),
                                     Event(3, 1, :clear, 1.5),
                                     Event(4, 1, :second, 2.0)])
  expected = log(0.5 * 2 * 4 * 1.5) - 2*0.25 - 3*0.75 - 4*0.5 - 2*0.5 - 3*1.0
  @test sum(replay(m, h)) ≈ expected
  @test sum(replay(m, retime(h, 1, 0.5))) ≈ expected + 0.25
  @test sum(replay(m, History(g, m.initial, m.window))) == -6.0
  reversed = DiseaseGraph(reverse(states), reverse(edges); infectious=[:mild, :severe])
  reordered = EpidemicModel(ILM, reversed, population, m.initial, m.window, rates)
  @test sum(replay(reordered, h)) ≈ expected
  @test_throws ArgumentError EpidemicModel(TNILM, g, population, m.initial, m.window, rates)
  @test_throws ArgumentError EpidemicModel(PhyloILM, g, population, m.initial, m.window, rates)
  @test_throws ArgumentError EpidemicModel(ILM, g, population, m.initial, m.window,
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
  @test obs.model.graph === m.graph && obs.model.population === m.population
  @test obs.model.observations === visits && obs.law === visits
  @test m.observations === nothing
  @test isfinite(replay(m, sim.history; law=visits, data=obs.data).observation)
end

@testset "A zero hazard can restart at a change point" begin
  g = DiseaseGraph(SI)
  population = Population(DataFrame(id=[1]))
  rates = (infection=(p, pop, i, states, period) -> period == 1 ? 0.0 : 8.0,)
  m = EpidemicModel(ILM, g, population, [:S], (0.0, 10.0), rates; changes=[2.0])
  h = History(g, [:S], m.window, [Event(1, 1, :infection, 2.0)])
  @test sum(replay(m, h)) == log(8.0)
  @test sum(replay(m, retime(h, 1, 1.9))) == -Inf
  @test sum(replay(m, History(g, [:S], m.window))) == -64.0
  sim = simulate!(StableRNG(32), Simulation(m))
  @test length(sim.history) == 1
  @test first(sim.history).time > 2.0
  @test sum(replay(m, sim.history)) ≈ log(8.0) - 8 * (first(sim.history).time - 2)
  for points in ([2.0, 1.0], [1.0, 1.0], [NaN], [0.0], [10.0])
    @test_throws ArgumentError EpidemicModel(ILM, g, population, [:S], m.window,
                                             rates; changes=points)
  end
  for value in (NaN, Inf, -0.1)
    @test_throws DomainError EpidemicModel(ILM, g, population, [:S], m.window,
                                             (infection=value,))
  end
  stopped = EpidemicModel(ILM, DiseaseGraph([:still], Transition[]), population,
                           [:still], m.window, NamedTuple())
  @test isempty(simulate!(MersenneTwister(8), Simulation(stopped)).history.events)
end

@testset "Source priors and a latent initial case" begin
  g = DiseaseGraph(SEIR)
  pop = Population(DataFrame(id=[1, 2]))
  rates = (exposure=SourceRates(1.0, [0.0 2.0; 0.0 0.0]), infection=1.0, removal=0.5)
  prior = TNPrior([1.0, 0.5], [0.0 0.25; 1.0 0.0])
  m = EpidemicModel(TNILM, g, pop, [:E, :S], (0, 4), rates; tnprior=prior)
  h = History(g, m.initial, m.window, [Event(3, 1, :infection, 1), Event(5, 2, :exposure, 2)])
  links = [Transmission(EpisodeID(2, 5), EpisodeID(1, 0))]
  @test replay(m, h; sources=links).source ≈ log(0.5)
  @test replay(m, retime(h, 3, 3); sources=links).source == -Inf
  @test replay(m, h; sources=[links; links]).source == -Inf
  @test replay(m, h; sources=Transmission[]).source == -Inf
  @test_throws ArgumentError replay(m, h)
  @test_throws ArgumentError EpidemicModel(ILM, g, pop, m.initial, m.window,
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
  h = History(g, [:S, :S], (0, 5), [Event(1, 1, :acquire, 1),
                                     Event(2, 2, :acquire, 2),
                                     Event(3, 1, :recover, 3)])
  a, b = EpisodeID(1, 1), EpisodeID(2, 2)
  links = [Transmission(a, nothing), Transmission(b, a)]
  view = TransmissionNetwork(h, links)
  @test view.external == [true, false]
  @test view.internal == Bool[0 1; 0 0]
  @test_throws ArgumentError TransmissionNetwork(h, [links[1]])
  @test_throws ArgumentError TransmissionNetwork(retime(h, 1, 2.5), links)
  h2 = History(g, h.initial, h.window, [h.events; Event(4, 1, :acquire, 4)])
  @test_throws ArgumentError TransmissionNetwork(h2, [links; Transmission(EpisodeID(1, 4), b)])
  seir = History(DiseaseGraph(SEIR), [:E, :R, :I, :S], (0, 1))
  @test TransmissionNetwork(seir, Transmission[]).external == [true, true, true, false]
end

@testset "Source eligibility at a zero-time pressure change" begin
  g = DiseaseGraph(SI)
  pop = Population(DataFrame(id=1:2))
  r = SourceRates(LocalRate((p, pop, i, states, k) -> k == 1 ? 1.0 : 0.0),
                  LocalRate((p, pop, i, j, states, k) -> k == 1 ? 0.0 : 1.0))
  model(t) = EpidemicModel(TNILM, g, pop, [:I,:S], (-1,1), (infection=r,); changes=t)
  @test_throws ArgumentError model([-0.0, 0.0])
  link = Transmission(EpisodeID(2,1), EpisodeID(1,0))
  for t in (-0.0,0.0), u in (-0.0,0.0)
    m = model([u])
    h = History(g, m.initial, m.window, [Event(1,2,:infection,t)])
    @test sample_sources(StableRNG(92),m,h) == [link]
    @test sum(replay(m,h; sources=[link])) == -1
    @test replay(m,h; sources=[link], incremental=true) == replay(m,h; sources=[link])
    @test replay(m,h; sources=[Transmission(link.child,nothing)]).source == -Inf
  end
end

@testset "A longer window retains earlier events and sources" begin
  pop = Population(DataFrame(id=1:3))
  g = DiseaseGraph(:SIS)
  pressure(p,pop,i,states,k) = k == 2 ? 0.0 : 3.0
  rates = (acquire=SourceRates(LocalRate(pressure), zeros(3,3)), recover=1.0)
  for family in (ILM, TNILM)
    model(b, changes) = EpidemicModel(family, g, pop, [:I,:S,:S], (0,b), rates; changes=changes)
    early = simulate!(StableRNG(84), Simulation(model(1.0,Float64[])))
    start = copy(early.history.events)
    @test !isempty(start)
    sim = Simulation(model(4.0,[1.0,2.0]))
    simulate!(StableRNG(85), sim; from=early)
    @test sim.history.events[1:length(start)] == start == early.history.events
    @test all(e -> e.transition != :acquire || !(1 <= e.time < 2), sim.history)
    @test isfinite(sum(replay(sim.model, sim.history; sources=sim.sources)))
    if family === TNILM
      @test !isempty(early.sources)
      @test sim.sources[1:length(early.sources)] == early.sources
    else
      @test sim.sources === nothing
    end
    saved = sim.history
    @test_throws ArgumentError simulate!(sim; from=early, nmax=0)
    @test_throws ArgumentError simulate!(sim; from=sim)
    @test sim.history === saved
  end
end

@testset "Extending follow-up cannot replace an unsupported parent" begin
  rng = StableRNG(319)
  pop = Population(DataFrame(id=1:2))
  pair = [0.0 1.0; 0.0 0.0]
  model(b, prior) = EpidemicModel(TNILM, SI, pop, [:I, :S], (0, b),
    (infection=SourceRates(50.0, pair),); tnprior=prior)
  early = simulate!(rng, Simulation(model(1, TNPrior(zeros(2), pair))))
  @test first(early.sources).source == EpisodeID(1, 0)
  extended = Simulation(model(2, TNPrior(ones(2), zeros(2, 2))))
  @test_throws ArgumentError simulate!(rng, extended; from=early)
  @test extended.history === nothing
  impossible = Simulation(model(2, TNPrior(zeros(2), zeros(2, 2))))
  @test_throws ArgumentError simulate!(rng, impossible; attempts=1)
  @test impossible.history === nothing
end

@testset "Finite follow-up with very small pressure" begin
  pop = Population(DataFrame(id=[1]))
  rf = RiskFunctions{SI}((p, pop, i) -> 1e-310, (p, pop, i) -> 1.0,
                         (p, pop, i, j) -> 0.0, (p, pop, i) -> 1.0)
  rp = RiskParameters{SI}(fill(Float64[], 4)...)
  for family in (ILM, TNILM)
    sim = Simulation(family, pop, [:S], rf, rp)
    simulate!(StableRNG(8), sim; tmax=1.0)
    @test sim.time == 1.0 && isnan(sim.events.infection[1])
  end
  # Use a draw from the same stream to place the first jump exactly
  # on the right endpoint, which belongs to the follow-up interval.
  t = randexp(StableRNG(62))
  m = EpidemicModel(ILM, SI, pop, [:S], (0, t), (infection=1.0,))
  h = simulate!(StableRNG(62), Simulation(m)).history
  @test length(h) == 1 && first(h).time == t
  @test replay(m, h).epidemic == -t
end

@testset "Compact simulation retries from its last completed jump" begin
  pop = Population(DataFrame(id=1:5))
  initial = [:I, :S, :S, :S, :S]
  pressure = zeros(5, 5)
  pressure[1, 2] = 3.0
  pressure[2, 3] = 5.0
  pressure[3, 4] = 7.0
  pressure[3, 5] = 11.0
  failure = Ref((0, 0))
  function pair(p, pop, i, j)
    failure[] == (i, j) && error("pair callback failed")
    return pressure[j, i]
  end
  rf = RiskFunctions{SI}((p, pop, i) -> 0.0, (p, pop, i) -> 1.0,
                         pair, (p, pop, i) -> 1.0)
  rp = RiskParameters{SI}(fill(Float64[], 4)...)

  for family in (ILM, TNILM)
    sim = Simulation(family, pop, initial, rf, rp)
    control = Simulation(family, pop, initial, rf, rp)
    simulate!(StableRNG(11), sim; nmax=1)
    simulate!(StableRNG(11), control; nmax=1)

    # The next jump would enable two pair rates. Only the first is updated.
    failure[] = (5, 3)
    @test_throws ErrorException simulate!(StableRNG(12), sim)
    @test sim.time == control.time
    @test sim.disease_states == control.disease_states
    @test sim.iterations == control.iterations == 1
    @test isequal(sim.events.infection, control.events.infection)
    if family === TNILM
      @test sim.sources == control.sources
    end

    # A callback can also fail while rebuilding the last accepted rates.
    failure[] = (3, 2)
    retry_rng = StableRNG(13)
    control_rng = copy(retry_rng)
    @test_throws ErrorException simulate!(retry_rng, sim)
    failure[] = (0, 0)
    simulate!(retry_rng, sim)
    simulate!(control_rng, control)

    @test sim.time == control.time
    @test sim.iterations == control.iterations == 4
    @test sim.disease_states == control.disease_states == fill(:I, 5)
    @test sim.events.infection == control.events.infection
    @test sim.event_rates.infection == control.event_rates.infection
    @test rand(retry_rng) == rand(control_rng)
    if family === TNILM
      @test sim.transmission_rates.external == control.transmission_rates.external
      @test sim.transmission_rates.internal == control.transmission_rates.internal
      @test sim.transmission_rates.internal[1, 2] == 3.0
      @test sim.sources == control.sources
    end
  end
end

@testset "Fixed-window simulation retries without replacing its accepted history" begin
  fail = Ref(false)
  removal = LocalRate((p, pop, i, states, period) -> fail[] ? error("removal callback failed") : 4.0)
  rates = (infection=5.0, removal=removal)
  m = EpidemicModel(ILM, SIR, Population(DataFrame(id=[1])), [:S], (0, 10), rates)
  sim = simulate!(StableRNG(21), Simulation(m))
  accepted = sim.history

  fail[] = true
  @test_throws ErrorException simulate!(StableRNG(22), sim)
  @test sim.history === accepted

  fail[] = false
  simulate!(StableRNG(22), sim)
  control = simulate!(StableRNG(22), Simulation(m))
  @test length(sim.history) == 2
  @test sim.history.events == control.history.events
end
