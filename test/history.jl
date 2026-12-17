@testset "Individual-level model families" begin
  @test ILM <: AbstractILM
  @test TNILM <: AbstractILM && !(TNILM <: ILM)
  @test PhyloILM <: AbstractILM && !(PhyloILM <: ILM)
  @test TransmissionNetworkILM === TNILM
  @test PhylodynamicILM === PhyloILM
end

@testset "Transition identities and finite histories" begin
  states = [:at_risk, :infected, :mild, :severe, :recovered, :protected,
            :ward, :isolating, :released]
  edges = [Transition(:local, :at_risk, :infected; acquisition=true),
           Transition(:imported, :at_risk, :infected; acquisition=true),
           Transition(:improve, :infected, :mild), Transition(:worsen, :infected, :severe),
           Transition(:clear, :mild, :at_risk), Transition(:admit, :severe, :ward)]
  graph = DiseaseGraph(states, edges; infectious=[:mild, :severe],
                       labels=Dict(:at_risk => "At risk"), colors=Dict(:at_risk => :gray))
  events = [Event(12, 1, :local, 0.2), Event(5, 2, :imported, 0.4),
            Event(2, 1, :improve, 0.5), Event(1, 1, :clear, 1.0),
            Event(3, 1, :imported, 1.5)]
  h = History(graph, fill(:at_risk, 2), (0, 2), reverse(events))
  @test collect(h) == events
  @test [e.id for e in events_for(h, 1)] == [12, 2, 1, 3]
  @test [e.id for e in acquisitions(h, 1)] == [12, 3]
  @test state_at(h, 1, 0.2; side=:left) == :at_risk
  @test state_at(h, 1, 0.2) == :infected
  @test state_at(h, 1, 1) == :at_risk
  @test sum(summary(h).count) == 2
  @test sum(state_counts(h, 0.2)[s] for s in states) == 2
  @test state_counts(h, 0.5)[:mild] == 1
  @test state_counts(h, 0.5; side=:left)[:mild] == 0
  @test state_counts(h, 0.5; side=:left)[:infected] == 2
  @test_throws ArgumentError state_counts(h, -1)
  @test_throws ArgumentError state_at(h, 1, 2.1)
  @test_throws ArgumentError state_at(h, 1, 0; side=:neither)
  other = DiseaseGraph([:at_risk, :severe], [Transition(:local, :at_risk, :severe)])
  @test transition(other, :local).to == :severe
  @test transition(graph, :local).to == :infected
  @test !transition(other, :local).acquisition
  @test [e.id for e in retime(h, 5, 0.1)] == [5, 12, 2, 1, 3]
  @test first(h).id == 12
  @test_throws ArgumentError retime(h, 5, 0.2)
  @test_throws ArgumentError retime(h, 2, 0.1)
  @test_throws ArgumentError retime(h, 1, 0.0)
  @test_throws ArgumentError retime(h, 3, 2.1)
  @test_throws ArgumentError retime(h, 4, 1.2)
  @test_throws ArgumentError History(graph, [:at_risk], (0, 2), events)
  @test_throws ArgumentError History(graph, [:absent], (0, 2))
  @test_throws ArgumentError History(graph, [:mild], (0, Inf))
  @test_throws ArgumentError History(graph, [:mild], (-floatmax(Float64), floatmax(Float64)))
  @test_throws ArgumentError History(graph, [:mild], (0, 2), [Event(1, 1, :onset, 1)])
  @test_throws ArgumentError History(graph, [:mild], (0, 2), [
    Event(1, 1, :clear, 1), Event(1, 1, :local, 2)])
  @test_throws ArgumentError Event(1, 1, :mild, NaN)
  @test_throws ArgumentError DiseaseGraph([:a, :a], Transition[])
  @test_throws ArgumentError DiseaseGraph([:a, :b], edges)
  @test_throws ArgumentError DiseaseGraph(states, [edges; edges])
  @test_throws ArgumentError DiseaseGraph(states, edges; infectious=[:absent])
  @test_throws ArgumentError Events{SI}(h)
  recipe = Pathogen.RecipesBase.apply_recipe
  @test length(recipe(Dict{Symbol,Any}(), h)) == 9
  s = first(recipe(Dict{Symbol,Any}(), h, :at_risk))
  @test s.args == ([0, 0.2, 0.4, 1.0, 1.5, 2.0], [2, 1, 0, 1, 0, 0])
  @test s.plotattributes[:linecolor] == :gray
  @test s.plotattributes[:label] == "At risk"
  @test s.plotattributes[:seriestype] == :steppost
  @test Pathogen._count_by_state(h, :mild, 0.5) == 1
  @test_throws ArgumentError Pathogen._count_by_state(h, :other, 0.5)
end

@testset "Compact course histories share state queries" begin
  for S in (SI, SIR, SEI, SEIR)
    graph = DiseaseGraph(S)
    @test first(graph.transitions).acquisition
    @test first(graph.transitions).to == (S in (SEIR, SEI) ? State_E : State_I)
    initial = [State_I, State_S, State_S]
    events = Events{S}(initial)
    for (k, t) in enumerate(graph.transitions)
      events[t.to][2] = 1.0 * k
    end
    h = History(events, (0, 4))
    @test h.initial == initial
    @test isequal(convert(Matrix{Float64}, Events{S}(h)), convert(Matrix{Float64}, events))
    for time in (0, 1, 2, 3, 4), i in eachindex(initial), side in (:left, :right)
      @test state_at(h, i, time; side=side) == state_at(events, i, time; side=side)
    end
  end
  rf = RiskFunctions{SIR}((p, pop, i) -> 0.0, (p, pop, i) -> 1.0,
                          (p, pop, i, j) -> 0.0, (p, pop, i) -> 1.0, (p, pop, i) -> 0.5)
  rp = RiskParameters{SIR}(fill(Float64[], 5)...)
  sim = Simulation(Population(DataFrame(id=[1])), [:R], rf, rp)
  @test simulate!(MersenneTwister(10), sim).iterations == 0
  @test simulate!(MersenneTwister(11), sim; tmax=5.0).time == 5
  obs = observe(MersenneTwister(12), sim, Uniform(), Uniform())
  @test obs.infection == obs.removal == [-Inf]
end

@testset "Compact simulation stops without rewinding" begin
  rf = RiskFunctions{SI}((p, pop, i) -> 1.0, (p, pop, i) -> 1.0,
                         (p, pop, i, j) -> 0.0, (p, pop, i) -> 1.0)
  rp = RiskParameters{SI}(fill(Float64[], 4)...)
  for family in (ILM, TNILM)
    sim = Simulation(family, Population(DataFrame(id=1:2)), rf, rp)
    rng = MersenneTwister(127)
    untouched = copy(rng)
    @test simulate!(rng, sim; nmax=0).iterations == 0
    @test simulate!(rng, sim; tmax=0.0).time == 0
    @test rand(rng) == rand(untouched)
    @test simulate!(rng, sim; nmax=1).iterations == 1
    t = sim.time
    @test simulate!(rng, sim; nmax=1).time == t
    @test_throws ArgumentError simulate!(rng, sim; tmax=t-1)
    @test_throws ArgumentError simulate!(rng, sim; nmax=-1)
    @test_throws ArgumentError simulate!(rng, sim; pmax=0.0)
    @test sim.time == t
    @test simulate!(rng, sim; nmax=2).iterations == 2
  end
end

@testset "Separation of entry episodes, infectiousness and conditioning" begin
  g = DiseaseGraph(:SEIRS)
  @test g.episode_states == Set([:E, :I])
  @test g.infectious == Set([:I])
  @test transition(g, :acquire).to == :E
  @test transition(g, :wane).to == :S
  @test_throws ArgumentError DiseaseGraph(g.states, g.transitions; infectious=[:I], episode_states=[:I])
  pop = Population(DataFrame(id=1:3))
  h = History(g, [:E, :S, :R], (0, 4),
    [Event(1, 1, :progress, 1), Event(2, 2, :acquire, 2), Event(3, 3, :wane, 3)])
  rates = (acquire=SourceRates(0.5, ones(3, 3)), progress=0.5, recover=1.0, wane=0.1)
  model = EpidemicModel(TNILM, g, pop, h.initial, h.window, rates)
  child = EpisodeID(2, 2)
  @test source_probabilities(model, h)[child][EpisodeID(1, 0)] ≈ 2/3
  @test isempty(collect(acquisitions(h, 1)))
  @test sum(replay(model, retime(h, 1, 2.5);
                   sources=[Transmission(child, EpisodeID(1, 0))])) == -Inf
  @test_throws ArgumentError EpidemicModel(ILM, g, pop, h.initial, h.window, rates; conditioning=:other)
  # The roster order within a tied column determines the second jump rate.
  dates = Events{SIR}([1.0, 1.0, -Inf], [NaN, NaN, 1.0])
  tied = History(dates)
  @test [e.individual for e in tied] == [1, 2, 3]
  @test state_at(tied, 1, 1; side=:left) === :S
  @test state_at(tied, 1, 1) === :I
  @test_throws ArgumentError History(dates, (0.0, 2.0))
  pressure = SourceRates(0.0, [0.0 2 0; 7 0 0; 1 1 0])
  x = (infection=pressure, removal=0.5)
  legacy = EpidemicModel(ILM, tied.graph, pop, tied.initial, tied.window, x; conditioning=:legacy)
  @test replay(legacy, tied).epidemic ≈ log(1/2.5) + log(3) + log(0.5)
  fixed = EpidemicModel(ILM, tied.graph, pop, tied.initial, tied.window, x)
  @test replay(fixed, tied).epidemic == -Inf
end

@testset "Person networks distinguish entry episodes from bystanders" begin
  h = History(DiseaseGraph(SIR), [:I, :S, :R], (0, 1))
  net = TransmissionNetwork(h.initial)
  @test isempty(Pathogen._episode_links(h, net))
  for k in 1:3
    bad = deepcopy(net)
    bad.external[k] = !net.external[k]
    @test_throws ArgumentError Pathogen._episode_links(h, bad)
  end
  net.internal[1, 2] = true
  @test_throws ArgumentError Pathogen._episode_links(h, net)
end
