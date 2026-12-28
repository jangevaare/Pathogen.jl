using Test, Pathogen, Random, StableRNGs

@testset "Event labels are editing handles, not evidence" begin
  rng = MersenneTwister(114)
  g = DiseaseGraph(SI)
  m = EpidemicModel(ILM, g, Population(DataFrame(id=[1])), [:S], (0, 1),
                    (infection=1.0,))
  h = History(g, m.initial, m.window, [Event(90, 1, :infection, 0.5)])
  # An observation of the first onset should stay possible when a replacement
  # is drawn. Arbitrary user IDs must never change the likelihood.
  law = CallbackObservation((rng, h, p) -> first(h).id, (h, x, p) -> log(first(h).id);
                            support=(h, x, p) -> length(h) == 1 && first(h).id == x)
  @test observe(rng, h, law) == 1
  @test observation_loglikelihood(h, law, 1) == 0.0
  @test first(h).id == first(retime(h, 90, 0.1)).id == 90
  fit = MCMC(m, law, 1)
  start!(rng, fit; history=h)
  iterate!(rng, fit, 40)
  draws = first(fit.markov_chains).draws
  @test length(unique([first(d.history).time for d in draws])) > 2
  # Accumulating differences of successive waiting times rounds in a
  # different order from computing each waiting time afresh.
  @test all(d -> isapprox(d.score, replay(fit, d); rtol=0, atol=32eps()), draws)
  @test all(d -> d.score.observation == 0, draws)
  @test first(first(draws).history).id == 90

  pair = History(g, [:S, :S], (0, 1), [Event(84, 2, :infection, 0.25),
                                       Event(77, 1, :infection, 0.5)])
  reporting = DelayedReports([:infection], Dict(1 => [(0, 1)], 2 => [(0, 1)]);
    delay=(path, e, p) -> Uniform(0.0, e.id / 10),
    detection=(path, e, p) -> first(path).id == 2 && e.id == e.individual ? 1.0 : 0.0)
  data = observe(rng, pair, reporting)
  @test length(data) == 2
  @test observation_loglikelihood(pair, reporting, data) ≈ log(50)
  @test first(pair).id == 84
end

@testset "Explicit path bounds reject proposals with no reverse support" begin
  rng = MersenneTwister(91)
  g = DiseaseGraph(:SIS)
  for family in (ILM, TNILM)
    rates = (acquire=SourceRates(5.0, zeros(2, 2)), recover=4.0)
    m = EpidemicModel(family, g, Population(DataFrame(id=1:2)), [:S, :S], (0, 1), rates)
    h = History(g, m.initial, m.window, [Event(3, 2, :acquire, 0.2)])
    over = History(g, m.initial, m.window, [h.events; Event(4, 1, :acquire, 0.5)])
    fit = MCMC(m; fixed_paths=Dict(2=>h.events), nmax=0)
    @test_throws ArgumentError start!(rng, fit; history=over)
    @test isempty(fit.markov_chains)
    start!(rng, fit; history=h)
    iterate!(rng, fit, 5)
    iterate!(rng, fit, 10)
    chain = first(fit.markov_chains)
    @test length(chain) == 15
    @test all(d -> d.history.events == h.events, chain.draws)
    @test all(d -> d.score == replay(fit, d), chain.draws)
    other = MCMC(m; fixed_paths=Dict(2=>h.events))
    start!(rng, other; history=over)
    @test sum(replay(fit, first(other.markov_chains).current)) == -Inf
  end

  # The bound is per hidden person even for automatically simulated starts.
  m = EpidemicModel(ILM, DiseaseGraph(SI), Population(DataFrame(id=1:2)),
                    [:S, :S], (0, 1), (infection=100.0,))
  fit = MCMC(m; nmax=1)
  start!(rng, fit; attempts=2)
  @test length(first(fit.markov_chains).current.history) == 2
  @test_throws ArgumentError start!(rng, MCMC(m; nmax=0); attempts=2)
end

@testset "Simulation conditions on source support" begin
  graph, pop = DiseaseGraph(SI), Population(DataFrame(id=[1]))
  m = EpidemicModel(TNILM, graph, pop, [:S], (0, 1),
                    (infection=SourceRates(2.0, zeros(1, 1)),);
                    tnprior=TransmissionNetworkPrior([0.0], zeros(1, 1)))
  sim = simulate!(MersenneTwister(11), Simulation(m))
  @test isempty(sim.history.events) && isempty(sim.sources)
  @test sum(replay(m, sim.history; sources=sim.sources)) == -2
  @test_throws ArgumentError simulate!(MersenneTwister(11), sim; attempts=0)
  @test isempty(sim.history.events)
end

@testset "Fixed trajectories agree across dispersed starts" begin
  graph = DiseaseGraph(SI)
  m = EpidemicModel(ILM, graph, Population(DataFrame(id=1:2)),
                    [:S, :S], (0, 1), (infection=1.0,))
  known = History(graph, m.initial, m.window, [Event(91, 2, :infection, 0.2)])
  blank = History(graph, m.initial, m.window)
  other = History(graph, m.initial, m.window, [Event(7, 2, :infection, 0.2),
                                               Event(91, 1, :infection, 0.1)])
  rng = MersenneTwister(82)
  fit = MCMC(m; fixed_paths=Dict(2=>known.events))
  start!(rng, fit; history=known)
  start!(rng, fit; history=other)
  iterate!(fit, 15)
  @test summary(fit).p_acquired[2] == 1.0
  @test_throws ArgumentError start!(rng, fit; history=blank)
  @test_throws ArgumentError start!(rng, fit, 2; history=retime(known, 91, 0.3), distributed=true)
  @test length(fit.markov_chains) == 2
  @test all(c -> isapprox(c.current.score, replay(fit, c.current); rtol=0, atol=32eps()), fit.markov_chains)
  fixed = MCMC(m; fixed_paths=blank)
  start!(rng, fixed; history=blank)
  @test_throws ArgumentError start!(rng, fixed; history=known)
  @test sum(replay(fixed, first(fit.markov_chains).current)) == -Inf
  iterate!(fixed, 5)
  @test summary(fixed).p_acquired == [0.0, 0.0]
  @test isempty(move_diagnostics(fixed).attempts)

  # A known case set still has unknown parents. Count actual draws
  # from this conditional instead of failed path proposals.
  joint = EpidemicModel(TNILM, graph, m.population, m.initial, m.window,
                        (infection=SourceRates(1.0, ones(2, 2)),))
  fixed_links = MCMC(joint; fixed_paths=other)
  start!(StableRNG(35), fixed_links; history=other)
  iterate!(StableRNG(36), fixed_links, 16)
  diag = move_diagnostics(fixed_links)
  @test diag.kind == [:gibbs] && diag.attempts == [16] && diag.infeasible == [0]
  @test first(diag.changed) > 0
  @test all(d -> d.history.events == other.events && d.score ≈ replay(fixed_links, d),
            first(fixed_links.markov_chains).draws)
end

@testset "Replay and reconstruction use the receiving fit's fixed inputs" begin
  rng = MersenneTwister(718)
  pop = Population(DataFrame(id=[1, 2]))
  rate(p, pop, i, states, period) = p.outside[i] * p.scale
  pair(p, pop, i, j, states, period) = p.contact
  m = EpidemicModel(ILM, DiseaseGraph(SI), pop, [:S, :I], (0, 1),
                    (infection=SourceRates(rate, pair),))
  empty = History(m.graph, m.initial, m.window)
  p = (outside=[1.0, 0.0], contact=0.0, scale=1.0)
  other = (contact=2.0, outside=[0.0, 0.0], scale=1.5)
  fit = MCMC(m; parameters=p)
  foreign = MCMC(m; parameters=other)
  start!(rng, fit; history=empty)
  start!(rng, foreign; history=empty)
  own = first(first(fit.markov_chains).draws)
  d = first(foreign.markov_chains).current
  @test own.parameters.outside !== p.outside
  @test replay(fit, own) == own.score
  @test sum(replay(fit, d)) == -1.0
  @test sum(replay(m, empty, d.parameters)) == sum(replay(foreign, d)) == -2.0

  uncertain = MCMC(m; parameters=p, priors=(scale=Uniform(1.0, 2.0),))
  @test sum(replay(uncertain, d)) == -1.5
  changes = History(m.graph, m.initial, m.window, [Event(9, 1, :infection, 0.5)])
  start!(rng, foreign; history=changes)
  draw = last(foreign.markov_chains).current
  @test first(sample_sources(rng, fit, draw)).source === nothing
  @test first(sample_sources(rng, foreign, draw)).source == EpisodeID(2, 0)
  lacking = Pathogen.HistoryDraw(changes, (other=1.0,), nothing, d.score)
  @test_throws ArgumentError replay(uncertain, lacking)
  @test_throws ArgumentError sample_sources(rng, uncertain, lacking)
end

@testset "SIRS returns to susceptibility" begin
  g = DiseaseGraph(:SIRS)
  m = EpidemicModel(ILM, g, Population(DataFrame(id=[1])), [:S], (0, 5),
                    (acquire=5.0, recover=5.0, wane=5.0))
  h = simulate!(StableRNG(104), Simulation(m)).history
  @test length(collect(acquisitions(h))) > 1
  @test [e.transition for e in h.events[1:4]] == [:acquire, :recover, :wane, :acquire]
  @test state_at(h, 1, h.events[3].time) == :S
  @test sum(replay(m, h)) ≈ length(h) * log(5.0) - 25
end

@testset "A reversed SEIR link can invalidate an inherited child" begin
  g = DiseaseGraph(SEIR)
  m = EpidemicModel(TNILM, g, Population(DataFrame(id=1:3)), fill(:S, 3), (0, 1),
                    (exposure=SourceRates(0.1, ones(3, 3)), infection=2.0, removal=1.0))
  A, B, C = EpisodeID(1, 1), EpisodeID(2, 3), EpisodeID(3, 5)
  function course(a, i, b, j)
    return History(g, m.initial, m.window, [
      Event(1, 1, :exposure, a), Event(2, 1, :infection, i),
      Event(3, 2, :exposure, b), Event(4, 2, :infection, j),
      Event(5, 3, :exposure, 0.6), Event(6, 3, :infection, 0.75)])
  end
  before = course(0.15, 0.2, 0.5, 0.8)
  old = [Transmission(A, nothing), Transmission(B, A), Transmission(C, A)]
  @test isfinite(sum(replay(m, before; sources=old)))
  proposed = course(0.5, 0.9, 0.15, 0.3)
  reversed = [Transmission(B, nothing), Transmission(A, B), Transmission(C, A)]
  score = replay(m, proposed; sources=reversed)
  @test isfinite(score.epidemic)
  @test score.source == -Inf
  @test isfinite(sum(replay(m, proposed; sources=[reversed[1:2]; Transmission(C, B)])))
end
