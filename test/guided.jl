@testset "Guidance keeps the same expected jump count when splitting a window" begin
  graph = DiseaseGraph(:SIS)
  for duration in (1.0, 1e-9, 1e-300), extra in (0, 2, 8)
    omega, kernel = Pathogen._uniformization(graph, [0.5, 0.5], [0.5, 0.5], extra, duration)
    jump = exp(last(first(kernel.edges[1])))
    @test (omega * duration + extra) * jump ≈ 0.5 * duration
    @test jump + exp(kernel.hold[1]) ≈ 1
  end
end

@testset "Unrelated trajectories do not use up the starting grid" begin
  # One known event on each of 40 other paths. Only the final visit is
  # a boundary for person 1. The zero rate leaves no auxiliary points.
  n = 41
  m = ILM(Population(DataFrame(id=1:n)), SI([0.;ones(n-1)]);
          initial=fill(:S,n), window=(0.,1.))
  edge = only(m.graph.transitions).name
  fixed = Dict(i => [Event(i,i,edge, i/(n+1))] for i in 2:n)
  fit = MCMC(m, VisitSchedule([(1,1.)]), [false]; fixed_paths=fixed)
  start!(StableRNG(921), fit; initializer=GuidedStart(max_grid=1), attempts=1)
  start = first(fit.markov_chains).current
  @test isempty(events_for(start.history,1))
  @test length(start.history) == n - 1
  @test isfinite(sum(start.components))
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
  fit = MCMC(model; fixed_paths=Dict(1=>Event[]), constraints=[EventWindow(4, :acquire, 1.3)])
  start!(rng, fit; history=fixed, initializer=GuidedStart(), attempts=4)
  d = first(first(fit.markov_chains).draws)
  @test isempty(events_for(d.history, 1))
  @test 0.0 < first(acquisitions(d.history, 2)).time < first(acquisitions(d.history, 3)).time < 1.3
  @test first(acquisitions(d.history, 4)).time == 1.3
  @test [(l.source.individual, l.child.individual) for l in d.sources] == [(1, 2), (2, 3), (3, 4)]
  @test sum(d.score) ≈ sum(replay(fit, d))
end

@testset "A fixed infection needs a hidden intermediary under the network prior" begin
  # Person 1 can reach 3 directly, but this parent is ruled out.
  # The rare 1 → 2 jump must happen before the fixed infection of 3.
  pair = [0.0 1e-60 1.0; 0.0 0.0 2.0; 0.0 0.0 0.0]
  prior = TransmissionNetworkPrior(zeros(3), [0.0 1.0 0.0; 0.0 0.0 1.0; 0.0 0.0 0.0])
  model = EpidemicModel(TNILM, SI, Population(DataFrame(id=1:3)), [:I, :S, :S], (0, 2),
                        (infection=SourceRates(0.0, pair),); tnprior=prior)
  child = Event(31, 3, :infection, 1.0)
  fixed = History(model.graph, model.initial, model.window, [child])
  fit = MCMC(model; fixed_paths=Dict(1=>Event[],3=>[child]))
  init(n) = GuidedStart(backtracks=n, refinement=0)
  @test_throws Pathogen.StartExhausted start!(StableRNG(931), fit; history=fixed,
                                               initializer=init(0), attempts=1)
  start!(StableRNG(931), fit; history=fixed, initializer=init(1), attempts=1)
  d = first(fit.markov_chains).current
  middle = first(acquisitions(d.history, 2))
  @test 0.0 < middle.time < child.time
  @test collect(events_for(d.history, 3)) == [child]
  b = EpisodeID(2, middle.id)
  @test d.sources == [Transmission(b, EpisodeID(1, 0)), Transmission(EpisodeID(3, 31), b)]
  @test isfinite(sum(d.score)) && d.score ≈ replay(fit, d)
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

@testset "A dispersed start can retry after a parameter-dependent conflict" begin
  pop = Population(DataFrame(id=[1]))
  model = EpidemicModel(ILM, DiseaseGraph(:SIS), pop, [:I], (0,1), (acquire=0.0, recover=0.5))
  visits = VisitSchedule([(1, 0.0)]; sensitivity=(i,t,p) -> p.s < 0.5 ? 0.0 : 1.0)
  prior = Uniform(0,1)
  fit = MCMC(model, visits, [true]; parameters=(s=0.75,), priors=(s=prior,))
  # Select an unsupported first draw on the current Julia runtime.
  seed = findfirst(1:128) do k
    stream = MersenneTwister(first(rand(StableRNG(k), UInt64, 1)))
    rand(stream, prior) < 0.5
  end
  init = GuidedStart(refinement=0)
  @test_throws Pathogen.StartExhausted start!(StableRNG(seed), fit; initializer=init, attempts=1)
  start!(StableRNG(seed), fit; initializer=init, attempts=48)
  @test first(fit.markov_chains).current.parameters.s >= 0.5
  start!(StableRNG(seed), fit; initializer=GuidedStart(disperse=false), attempts=1)
  @test last(fit.markov_chains).current.parameters.s == 0.75
end

@testset "Score reporting callbacks on the complete roster" begin
  model = EpidemicModel(ILM, SI, Population(DataFrame(id=1:2)), [:S,:S], (0,1),
                        (infection=SourceRates(1.0, zeros(2,2)),))
  # The first person's report is possible only after constructing a
  # later acquisition in the other person's path.
  observed(h, e, p) = any(other -> other.time > 0.7, events_for(h, 2)) ? 1.0 : 0.0
  reports = DelayedReports([:infection], Dict(1 => [(0.0,1.0)]);
                           delay=Uniform(0.1,0.2), detection=observed)
  fit = MCMC(model, reports, [Report(1,0.5)]; constraints=[EventWindow(2,:infection,0.7,1.0)])
  start!(StableRNG(23), fit; initializer=GuidedStart(refinement=0), attempts=16)
  draw = first(fit.markov_chains).current
  @test 0.3 <= first(draw.history).time <= 0.4
  @test first(events_for(draw.history, 2)).time > 0.7
  @test isfinite(sum(replay(fit, draw)))
end

@testset "A negative baseline visit does not prevent a later exposure" begin
  pop = Population(DataFrame(id=1:2))
  model = EpidemicModel(TNILM, SI, pop, [:S, :S], (0, 2),
    (infection=SourceRates([0.0, 1.0], [0.0 0.0; 1.0 0.0]),))
  # Individual 2 must acquire after their own negative and before the pin.
  visits = VisitSchedule([(1, 0.0), (1, 0.1), (2, 0.3)])
  fit = MCMC(model, visits, [false, false, false]; constraints=[EventWindow(1, :infection, 1.0)])
  start!(StableRNG(35), fit; initializer=GuidedStart(), attempts=6)
  d = first(fit.markov_chains).current
  @test 0.3 < first(acquisitions(d.history, 2)).time < 1.0
  @test first(acquisitions(d.history, 1)).time == 1.0
  @test d.score ≈ replay(fit, d)
end

@testset "A rate can depend on an unobserved noninfectious state" begin
  graph = DiseaseGraph([:early, :late], [Transition(:advance, :early, :late)])
  rate(p, pop, i, states, period) = i == 2 || states[2] === :late ? 2.0 : 0.0
  model = EpidemicModel(ILM, graph, Population(DataFrame(id=1:2)), [:early, :early], (0, 2),
                        (advance=rate,))
  fit = MCMC(model; constraints=[EventWindow(1, :advance, 1.0)])
  start!(StableRNG(128), fit; initializer=GuidedStart(), attempts=32)
  d = first(fit.markov_chains).current
  @test state_at(d.history, 2, 1.0) == :late
  @test d.score ≈ replay(fit, d)
end
