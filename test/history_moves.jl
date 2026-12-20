struct ExternalDraw end
# Resample from an independent prior in a model with a constant likelihood.
function Pathogen.apply_move(rng, ::ExternalDraw, problem, draw, work)
  p = (x=rand(rng, problem.priors.x),)
  score = replay(problem.model, draw.history, p; priors=problem.priors)
  return HistoryDraw(draw.history, p, nothing, score)
end

@testset "External transitions report changes without guessing acceptance" begin
  rng = StableRNG(13)
  m = EpidemicModel(ILM, DiseaseGraph(SI), Population(DataFrame(id=[1])),
                    [:S], (0, 1), (infection=0.0,))
  fit = MCMC(m; parameters=(x=0.3,), priors=(x=Uniform(),))
  start!(rng, fit)
  iterate!(rng, fit, 3; moves=(ExternalDraw(), ResamplePath()))
  ext, mh = eachrow(move_diagnostics(fit))
  @test ext.kind == :callback && ismissing(ext.accepted)
  @test ext.changed == ext.attempts == 3
  @test mh.kind == :mh && mh.accepted == 3
  @test all(d -> sum(replay(fit, d)) ≈ sum(d.score), first(fit.markov_chains).draws)
end

@testset "Reject parameter proposals outside the prior support" begin
  d = InverseGamma(1.5, 1.0)
  priors = RiskPriors{SIR}(UnivariateDistribution[d],
                           (UnivariateDistribution[] for _ in 1:4)...)
  for x in (-0.5, 0.0, 0.1)
    p = RiskParameters{SIR}([x], (Float64[] for _ in 1:4)...)
    expected = x > 0 ? logpdf(d, x) : -Inf
    @test Pathogen.logprior(p, priors) == expected
    @test Pathogen._parameter_prior((spark=x,), (spark=d,)) == expected
  end
  @test Pathogen._prior_logpdf(Normal(), -0.1) == logpdf(Normal(), -0.1)
end

@testset "Joint, collapsed and temporarily augmented transitions" begin
  rng = MersenneTwister(620)
  for family in (TNILM, ILM)
    fit, known = history_fixture(family)
    start!(rng, fit; history=known)
    moves = family == TNILM ? (ResamplePath(), ShiftEventTime(0.25), ResampleSources()) :
                               (ResamplePath(), WithSources(ShiftEventTime(0.25)))
    iterate!(rng, fit, 150; moves=moves)
    mc = first(fit.markov_chains)
    @test any(d -> length(d.history) > 1, mc.draws)
    @test any(d -> length(d.history) == 1, mc.draws[2:end])
    @test all(d -> sum(replay(fit, d)) ≈ sum(d.score), mc.draws)
    @test all(d -> (d.sources === nothing) == (family == ILM), mc.draws)
    @test all(d -> collect(events_for(d.history, 2)) == known.events, mc.draws)
    if family == TNILM
      @test all(d -> length(d.sources) == length(collect(acquisitions(d.history))), mc.draws)
      @test any(d -> any(l -> l.child.individual == 2 && l.source !== nothing, d.sources), mc.draws)
      @test_throws ArgumentError iterate!(fit, 1; moves=(WithSources(ShiftEventTime(1)),))
    else
      @test all(d -> d.score.source == 0.0, mc.draws)
      @test !isempty(sample_sources(rng, fit, last(mc.draws)))
    end
    @test Pathogen._time_edit(known, first(known), -1.0) === nothing
    # Even an accidental edit of a chain's active vector cannot modify saved draws.
    saved = copy(last(mc.draws).history.events)
    empty!(mc.current.history.events)
    @test last(mc.draws).history.events == saved
  end
end

@testset "Impossible edits, rejection, and a fresh conditional" begin
  m = EpidemicModel(ILM, DiseaseGraph(SI), Population(DataFrame(id=[1])),
                    [:S], (0, 1), (infection=0.7,))
  h = History(m.graph, m.initial, m.window, [Event(1, 1, :infection, 0.5)])
  # Exact times have zero probability under a continuous unconstrained proposal.
  pinned = CallbackObservation((rng, h, p) -> h.events, (h, data, p) -> 0.0;
                               support=(path, data, p) -> path.events == data)
  fit = MCMC(m, pinned, h.events)
  rng = MersenneTwister(43)
  @test_throws ArgumentError start!(rng, fit; history=History(m.graph, m.initial, m.window))
  start!(rng, fit; history=h)
  iterate!(rng, fit, 10; moves=(ResamplePath(), ShiftEventTime(0.1)))
  @test all(d -> d.history.events == h.events, first(fit.markov_chains).draws)
  @test all(d -> d.score == replay(fit, d), first(fit.markov_chains).draws)

  law = VisitSchedule([(1, 1)]; sensitivity=(i, t, p) -> p.s, specificity=0.9)
  prior = Beta(9, 2)
  measured = MCMC(m, law, [true]; hidden=Int[], parameters=(s=0.6,), priors=(s=prior,))
  start!(rng, measured; history=h)
  # Saved scores contain a positive prior log density, including after a callback
  # that evaluates an unsupported point last.
  function probe(rng, logdensity, current)
    @test isfinite(logdensity(current))
    @test logdensity([0.9]) ≈ sum(replay(m, h)) + log(0.9) + logpdf(prior, 0.9)
    @test logdensity([1.2]) == -Inf
    return current
  end
  iterate!(rng, measured, 2; risk_update=probe)
  chain = first(measured.markov_chains)
  @test chain.current.parameters.s == 0.6
  @test_throws ArgumentError iterate!(rng, measured, 1; risk_update=(r, target, x) -> [1.2])
  @test length(chain) == 2
  @test sum(chain.current.score) ≈ sum(replay(measured, chain.current))
  iterate!(rng, measured, 12)
  # Prior times Bernoulli success is a scaled Beta(10,2) density.
  for d in chain.draws
    @test d.score.prior + d.score.observation ≈ log(9/11) + logpdf(Beta(10, 2), d.parameters.s)
  end
  @test all(d -> d.score == replay(measured, d), chain.draws)
  @test any(d -> d.score.prior > 0, chain.draws)
  @test_throws ArgumentError MCMC(m; priors=(s=prior,))
  @test_throws ArgumentError MCMC(m; hidden=[1, 1])
  @test_throws ArgumentError MCMC(m; hidden=[2])
  @test_throws ArgumentError start!(measured; parameters=(other=1,), history=h)
end

@testset "History workers and resumable streams" begin
  for M in (ILM, TNILM)
    serial, known = history_fixture(M)
    parallel = deepcopy(serial)
    start!(MersenneTwister(550), serial, 2; history=known)
    start!(MersenneTwister(550), parallel, 2; history=known, distributed=true)
    iterate!(serial, 12)
    iterate!(parallel, 3; distributed=true)
    iterate!(parallel, 9; distributed=true)
    @test typeof(Pathogen._model_only(serial).model) == typeof(parallel.problem.model)
    @test :markov_chains ∉ propertynames(Pathogen._model_only(parallel))
    for k in 1:2
      a, b = serial.markov_chains[k], parallel.markov_chains[k]
      @test a !== b
      @test [d.history.events for d in a.draws] == [d.history.events for d in b.draws]
      @test [d.sources for d in a.draws] == [d.sources for d in b.draws]
      @test [d.score for d in a.draws] == [d.score for d in b.draws]
      @test rand(copy(a.chain_rng)) == rand(copy(b.chain_rng))
    end
    a, b = parallel.markov_chains
    @test a.current.history.events !== b.current.history.events
    @test rand(copy(a.chain_rng)) != rand(copy(b.chain_rng))
  end
end

@testset "Source draws ignore occurrence labels" begin
  pop = Population(DataFrame(id=1:3))
  graph = DiseaseGraph(SI)
  initial = [:S, :S, :I]
  for candidates in (nothing, [[3, 2], [3, 1], [1, 2]])
    rates = (infection=SourceRates(1.0, ones(3, 3); candidates=candidates),)
    m = EpidemicModel(TNILM, graph, pop, initial, (0, 3), rates)
    # External pressure comes first. Internal sources follow the supplied
    # order. Relabel the same events without changing the physical draws.
    order = candidates === nothing ? [1, 3] : [3, 1]
    reference = MersenneTwister(647)
    expected = Tuple{Int,Int}[]
    for k in 1:64
      a = rand(reference) < 0.5 ? 0 : 3
      u = rand(reference)
      b = u < 1/3 ? 0 : u < 2/3 ? order[1] : order[2]
      push!(expected, (a, b))
    end
    for (x, y) in ((1, 2), (42, 7), (991, 833))
      h = History(graph, initial, (0, 3), [Event(x, 1, :infection, 1),
                                         Event(y, 2, :infection, 2)])
      rng = MersenneTwister(647)
      parent(link) = link.source === nothing ? 0 : link.source.individual
      draws = [Tuple(parent.(sample_sources(rng, m, h))) for k in 1:64]
      @test draws == expected
      @test rand(copy(reference)) == rand(rng)
    end
  end
end

@testset "Order and sources when dates are unordered" begin
  graph = DiseaseGraph(SI)
  pop = Population(DataFrame(id=1:3))
  initial = [:S, :S, :I]
  h = History(graph, initial, (0, 3), [Event(1, 1, :infection, 1),
                                      Event(2, 2, :infection, 2)])
  weights = [0.0 99.0 0.0; 99.0 0.0 0.0; 1.0 1.0 0.0]
  rates = (infection=SourceRates(0.0, weights),)
  @test Pathogen._exchange(Pathogen._exchange(h, 1, 2), 1, 2).events == h.events
  @test Pathogen._exchange(h, 1, 3) === nothing
  model = EpidemicModel(TNILM, graph, pop, initial, h.window, rates)
  fit = MCMC(model; hidden=[1, 2])
  start!(MersenneTwister(21), fit; history=h)
  iterate!(fit, 32; moves=(SwapPaths(),))
  mc = first(fit.markov_chains)
  order = [first(d.history).individual == 1 for d in mc.draws[2:end]]
  @test any(order) && !all(order)
  # A uniform pair either swaps or stays with equal probability. The
  # second infection then draws its parent conditional on that ordering.
  weights_by_order = Float64[]
  for history in (h, Pathogen._exchange(h, 1, 2))
    links = source_probabilities(model, history)
    first_case, second_case = history.events
    child = EpisodeID(second_case.individual, second_case.id)
    append!(weights_by_order, [links[child][EpisodeID(first_case.individual, first_case.id)],
                                links[child][EpisodeID(3,0)]] ./ 2)
  end
  @test weights_by_order ≈ [0.495, 0.005, 0.495, 0.005]
  kernel = repeat(transpose(weights_by_order), 4, 1)
  @test kernel' * weights_by_order ≈ weights_by_order
  @test all(d -> sum(replay(fit, d)) ≈ sum(d.score), mc.draws)
  @test source_probabilities(fit, 1).probabilities[(2, 1)] ≈ 0.99 * mean(.!order)
end
