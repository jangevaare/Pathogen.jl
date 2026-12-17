@testset "Guidance keeps the same expected jump count when splitting a window" begin
  graph = DiseaseGraph(:SIS)
  for duration in (1.0, 1e-9, 1e-300), extra in (0, 2, 8)
    omega, kernel = Pathogen._uniformization(graph, [0.5, 0.5], [0.5, 0.5], extra, duration)
    jump = exp(last(first(kernel.edges[1])))
    @test (omega * duration + extra) * jump ≈ 0.5 * duration
    @test jump + exp(kernel.hold[1]) ≈ 1
  end
end

@testset "Guided starts from perfect endpoint tests" begin
  rng = StableRNG(1402)
  graph = DiseaseGraph(:SIS)
  T = log(4.0)
  population = Population(DataFrame(id=1:20))
  model = EpidemicModel(ILM, graph, population, fill(:S, 20), (0.0, T),
                        (acquire=0.5, recover=0.5))
  tests = VisitSchedule([(i, T) for i in 1:20])
  results = [i <= 8 for i in 1:20]
  fit = MCMC(model, tests, results)
  start!(rng, fit, 3; initializer=GuidedStart(), attempts=1)
  @test length(fit.markov_chains) == 3
  @test all(c -> length(c.draws) == 1, fit.markov_chains)
  starts = [first(c.draws) for c in fit.markov_chains]
  for d in starts
    @test [state_at(d.history, i, T) === :I for i in 1:20] == results
    @test sum(d.score) ≈ sum(replay(fit, d))
  end
  @test length(Set(first(acquisitions(d.history, 1)).time for d in starts)) == 3
end

@testset "Guided exposures with zero external hazard" begin
  rng = StableRNG(512)
  graph = DiseaseGraph(:SIS)
  population = Population(DataFrame(id=1:4))
  pair = zeros(4, 4)
  for i in 1:3
    pair[i, i+1] = 1.5
  end
  model = EpidemicModel(TNILM, graph, population, [:I, :S, :S, :S], (0.0, 2.0),
                        (acquire=SourceRates(0.0, pair), recover=0.0))
  fixed = History(graph, model.initial, model.window)
  fit = MCMC(model; hidden=[2, 3, 4], constraints=[EventWindow(4, :acquire, 1.3)])
  start!(rng, fit; history=fixed, initializer=GuidedStart(), attempts=4)
  d = first(first(fit.markov_chains).draws)
  @test isempty(events_for(d.history, 1))
  @test 0.0 < first(acquisitions(d.history, 2)).time < first(acquisitions(d.history, 3)).time < 1.3
  @test first(acquisitions(d.history, 4)).time == 1.3
  @test [(l.source.individual, l.child.individual) for l in d.sources] == [(1, 2), (2, 3), (3, 4)]
  @test sum(d.score) ≈ sum(replay(fit, d))
end

@testset "Guided starts use recurrent report windows and retain fitted parameters" begin
  rng = StableRNG(940)
  graph = DiseaseGraph(:SIS)
  population = Population(DataFrame(id=[1]))
  recovery(p, pop, i, states, period) = p.recovery
  model = EpidemicModel(ILM, graph, population, [:S], (0.0, 2.0),
                        (acquire=1.0, recover=recovery))
  reports = DelayedReports([:acquire], Dict(1 => [(0.0, 2.0)]);
                           delay=Uniform(0.05, 0.1), detection=0.5,
                           suppress_on=[:recover], recurrent=true)
  dates = [Report(1, 0.35; occurrence=1), Report(1, 1.35; occurrence=2)]
  law = IndependentObservations(VisitSchedule([(1, 2.0)]), reports)
  fit = MCMC(model, law, ([false], dates);
             parameters=(recovery=1.0, constant=2.0), priors=(recovery=Uniform(0.8, 1.2),))
  init = GuidedStart(proposals=5, refinement=0)
  start!(rng, fit, 2; initializer=init, attempts=20)
  start!(rng, fit; initializer=init, parameters=(recovery=1.1,), attempts=20)
  draws = [first(c.draws) for c in fit.markov_chains]
  for d in draws
    onsets = collect(acquisitions(d.history, 1))
    @test 0.25 - eps() <= onsets[1].time <= 0.3 + eps()
    @test 1.25 - eps() <= onsets[2].time <= 1.3 + eps()
    @test state_at(d.history, 1, 2.0) === :S
    @test d.parameters.constant == 2.0
    @test isfinite(d.score.observation) && sum(d.score) ≈ sum(replay(fit, d))
  end
  @test draws[1].parameters.recovery != draws[2].parameters.recovery
  @test last(draws).parameters.recovery == 1.1
end

@testset "Guided starts distinguish an impossible visit from search exhaustion" begin
  rng = StableRNG(4510)
  graph = DiseaseGraph(:SIS)
  model = EpidemicModel(ILM, graph, Population(DataFrame(id=[1])), [:S], (0.0, 1.0),
                        (acquire=0.0, recover=0.5))
  impossible = MCMC(model, VisitSchedule([(1, 0.0)]), [true])
  @test_throws ArgumentError start!(rng, impossible; initializer=GuidedStart(), attempts=1)
  unsupported = MCMC(model, VisitSchedule([(1, 1.0)]), [true])
  failure = try
    start!(rng, unsupported; initializer=GuidedStart(), attempts=2)
    nothing
  catch err
    err
  end
  @test failure isa Pathogen.StartExhausted
  @test occursin("2 attempts", sprint(showerror, failure))
  @test occursin("individual 1", sprint(showerror, failure))
  @test isempty(unsupported.markov_chains)
end
