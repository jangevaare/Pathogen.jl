using Serialization

@testset "Named blocks adapt privately and freeze on an absolute sweep" begin
  # Fixed paths and a small positive log density exercise parameter-only updates.
  pop = Population(DataFrame(id=[1]))
  graph = DiseaseGraph(:SIS)
  model = EpidemicModel(ILM, graph, pop, [:S], (0, 1), (acquire=0.5, recover=0.5))
  fit = MCMC(model; parameters=(x=0.2, y=0.7, z=8.0), fixed_paths=History(model),
             priors=(x=Beta(2, 2), y=Beta(1.5, 1.5)))
  start!(StableRNG(29), fit, 2; history=History(graph, [:S], (0, 1)))
  other = deepcopy(fit)
  moves = (UpdateParameters(; block=:x, covariance=:prior),
           UpdateParameters(; block=(:y,), covariance=fill(0.01, 1, 1)))
  @test all(c -> c.adaptation_interval == 100 && c.adaptation_regularization == 1.e-6,
            fit.markov_chains)
  options = (adapt_until=11, adapt_cov=4, regularization=0.025, moves=moves)
  iterate!(other, 19; options...)
  iterate!(fit, 7; distributed=true, save_every=0, options...)
  # Sweep 7 falls between the refreshes at 4 and 8. A restart must
  # still refresh at 8 and again at the final warmup sweep of 11.
  fit = mktemp() do _, checkpoint
    serialize(checkpoint, fit)
    seekstart(checkpoint)
    deserialize(checkpoint)
  end
  changed = deepcopy(fit)
  iterate!(changed, 1; moves, adapt_cov=2, regularization=0.15, adapt_until=10)
  iterate!(changed, 3; moves)
  for chain in changed.markov_chains
    @test chain.adaptation_interval == 2
    @test chain.adaptation_regularization == 0.15
    @test chain.adaptation_until == 10
    @test all(block -> block.moments.n == 10, values(chain.tuning))
  end
  iterate!(fit, 4; distributed=true, save_every=3, moves)
  @test all(c -> length(c.draws) == 2, fit.markov_chains)
  frozen = [copy(c.tuning[1].covariance) for c in fit.markov_chains]
  @test fit.markov_chains[1].tuning[1] !== fit.markov_chains[2].tuning[1]
  @test frozen[1] != frozen[2]
  iterate!(fit, 8; save_every=3, moves)
  for (i, c) in enumerate(fit.markov_chains)
    whole = other.markov_chains[i]
    @test c.saved_sweeps == [0, 9, 12, 15, 18]
    @test c.log_posterior == whole.log_posterior[1 .+ c.saved_sweeps]
    @test c.current.parameters == whole.current.parameters
    @test c.current.parameters.z == 8
    @test all(d -> sum(d.score) ≈ sum(replay(fit, d)), c.draws)
    @test all(t -> t.moments.n == 11, values(c.tuning))
    @test frozen[i] == c.tuning[1].covariance == whole.tuning[1].covariance
    @test rand(copy(c.chain_rng)) == rand(copy(whole.chain_rng))
  end
  info = move_diagnostics(fit)
  @test size(info, 1) == 4 && all(==(19), info.attempts)
  @test all(==(:mh), info.kind) && all(info.changed .<= info.accepted)
  @test all(>(0), info.seconds)
  @test_throws ArgumentError iterate!(fit, 3; moves=(UpdateParameters(; block=:z),))
  @test_throws ArgumentError UpdateParameters(; block=(:x, :x))
  @test_throws ArgumentError UpdateParameters(; covariance=fill(-1.0, 1, 1))
  @test_throws ArgumentError iterate!(fit, 3; adapt_until=-1)
end

@testset "Split graph parameters condition on fresh sequence evidence" begin
  graph = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:2))
  initial = [:I, :S]
  h = History(graph, initial, (0, 2), [Event(1, 2, :acquire, 0.6)])
  samples = [SequenceSample(1, 1, 1.0, RNASeq("ACUA")),
             SequenceSample(2, 2, 1.25, RNASeq("ACUU"))]
  genetics = GeneticData(p -> JC69(p.clock), samples)
  model = EpidemicModel(PhyloILM, graph, pop, initial, h.window,
      (acquire=SourceRates((p, pop, i, states, t) -> p.spark, ones(2, 2)), recover=0.5);
      genetics=genetics)
  priors = (spark=Uniform(0.05, 0.95), clock=Uniform(0.05, 0.95))
  p = (spark=0.5, clock=0.2)
  fit = MCMC(model; parameters=p, priors=priors, fixed_paths=h, substitution_parameters=(:clock,))
  rng = StableRNG(901)
  start!(rng, fit; history=h)
  calls = Ref(0)
  function replacement(rng, target, x)
    calls[] += 1
    @test length(x) == 1 && isfinite(target(x))
    @test target([-1.0]) == -Inf
    return x
  end
  iterate!(rng, fit, 6; split_parameters=true, risk_update=replacement)
  mc = first(fit.markov_chains)
  @test calls[] == 6
  @test all(d -> d.parameters.spark == p.spark, mc.draws)
  @test any(d -> d.parameters.clock != p.clock, mc.draws)
  @test all(d -> d.score.genetic < 0 && sum(d.score) ≈ sum(replay(fit, d)), mc.draws)
  info = move_diagnostics(fit)
  @test sort(info.kind) == [:callback, :gibbs, :mh]
  @test all(ismissing, info.accepted[info.kind .!= :mh])
  @test_throws ArgumentError MCMC(model; parameters=p, priors=priors, substitution_parameters=(:other,))
  @test_throws ArgumentError iterate!(fit, 1; moves=(ResampleSources(),), split_parameters=true)
end

@testset "Conditional risk changes beside a large, fixed survival term" begin
  # The probability of the bystander's event-free path is constant in λ.
  # In Float64 both endpoint log densities round to -1e20.
  pop = Population(DataFrame(id=1:3))
  initial = fill(:S, 3)
  spark(p, pop, i) = i == 3 ? 1e20 : i == 2 ? p[1] : 1.0
  expected = log(2) - 1
  function probe(rng, target, x)
    @test target([2.0]) - target([1.0]) ≈ expected
    @test target([0.1]) == -Inf
    return x
  end

  g = DiseaseGraph(SI)
  h = History(g, initial, (-1, 1), [Event(1, 1, :infection, 0), Event(2, 2, :infection, 1)])
  model = EpidemicModel(ILM, g, pop, initial, h.window,
    (infection=(p, pop, i, s, t) -> spark((p.λ,), pop, i),); conditioning=:first_event)
  graph_fit = MCMC(model; parameters=(λ=1.0,), priors=(λ=Uniform(0.5, 2.5),), fixed_paths=h)
  start!(StableRNG(9), graph_fit; history=h)
  iterate!(StableRNG(10), graph_fit, 1; risk_update=probe)
  @test last(first(graph_fit.markov_chains).draws).score.epidemic == -1e20
end

@testset "Parameter changes within a large acquisition hazard" begin
  pop = Population(DataFrame(id=1:2))
  pair = LocalRate((p, pop, i, j, states, period) -> p.weight)
  function compare(rng, target, x)
    @test target([2.0]) - target([1.0]) ≈ -1.0
    return x
  end
  for family in (ILM,TNILM), spark in (1e20,1e100)
    m = EpidemicModel(family, SI, pop, [:I,:S], (0,1),
                      (infection=SourceRates(spark, pair),); changes=[0.125, 0.75])
    fit = MCMC(m; parameters=(weight=1.0,), priors=(weight=Uniform(0.5,2.5),), fixed_paths=History(m))
    start!(StableRNG(10), fit; history=History(m.graph, m.initial, m.window))
    iterate!(StableRNG(11), fit, 1; risk_update=compare)
    @test first(fit.markov_chains).current.score.epidemic == -spark
  end
end
