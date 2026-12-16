using Pathogen, Random, Test

@testset "Compact conventional sums preserve small Float32 contributions" begin
  pop = Population(DataFrame(id=1:4))
  initial = [:I, :I, :S, :S]
  unit(p, pop, i) = 1f0
  pair(p, pop, i, j) = i == 3 ? 4f-8 : 0f0
  rf = RiskFunctions{SI}(unit, unit, pair, unit)
  rp = RiskParameters{SI}(fill(Float64[], 4)...)
  events = Events{SI}([-Inf, -Inf, 1.0, NaN])
  small = 2 * Float64(4f-8)
  expected = log((1.0 + small) / (2.0 + small))
  for family in (TNILM, ContinuousTimeILM)
    sim = Simulation(family, pop, initial, rf, rp)
    @test sim.event_rates.infection[3] == 1.0 + small
    work = Pathogen.LikelihoodWorkspace(SI, 4, family)
    score = Pathogen.loglikelihood(rp, rf, events, pop, initial; workspace=work)[1]
    @test score ≈ expected atol=1e-14 rtol=0
  end
end

@testset "A removal without an onset requires a known initial case" begin
  rng = MersenneTwister(885)
  pop = Population(DataFrame(id=[1]))
  unit(p, pop, i) = 1.0
  pair(p, pop, i, j) = 1.0
  for course in (SIR, SEIR), family in (TNILM, ContinuousTimeILM)
    extents = course == SIR ? EventExtents{SIR}(0.2, 0.5) : EventExtents{SEIR}(0.3, 0.2, 0.5)
    obs = EventObservations{course}(family, [NaN], [1.5])
    rf = course == SIR ? RiskFunctions{SIR}(unit, unit, pair, unit, unit) :
                         RiskFunctions{SEIR}(unit, unit, pair, unit, unit, unit)
    priors = RiskPriors{course}(fill(UnivariateDistribution[], course == SIR ? 5 : 6)...)
    for state in (course == SIR ? [:S] : [:S, :E])
      fit = MCMC(obs, extents, pop, [state], rf, priors)
      @test_throws ArgumentError generate(rng, Events, fit)
      @test Pathogen._course_observation_score(fit, Events{course}([state])) == -Inf
    end
    known = MCMC(obs, extents, pop, [:I], rf, priors)
    generated = generate(rng, Events, known)
    @test generated.infection == [-Inf]
    @test 1 <= generated.removal[1] <= 1.5
    @test Pathogen._course_observation_score(known, generated) == 0.0
  end
end

@testset "A report without a sequence remains in the epidemic" begin
  pop = Population(DataFrame(id=1:4))
  initial = [:I, :S, :S, :S]
  # The unsampled second case has a sampled descendant, the fourth has none.
  rates(p, pop, i, j) = ((j, i) in ((1, 2), (2, 3), (1, 4))) ? p[1] : 0.0
  unit(p, pop, i) = 1.0
  rf = RiskFunctions{SI}((p, pop, i) -> 0.0, unit, rates, unit)
  none = UnivariateDistribution[]
  priors = RiskPriors{SI}(none, none, [Uniform(0.4, 0.8)], none)
  samples = Union{Nothing,RNASeq}[RNASeq("AC"), nothing, RNASeq("AG"), nothing]
  reports = [-Inf, 1.0, 2.0, 3.0]
  obs = EventObservations{SI}(copy(reports), samples)
  fit = MCMC(obs, EventExtents{SI}(0.25), pop, initial, rf, priors,
             JC69abs, UnivariateDistribution[Uniform(0.01, 0.1)])
  rng = MersenneTwister(285)
  start!(rng, fit; attempts=5)
  chain = first(fit.markov_chains)
  for split in (false, true)
    iterate!(rng, fit, 3, 0.05; split_parameters=split, adapt_cov=0, progress=false)
    events, net = last(chain.events), last(chain.transmission_network)
    @test all(isfinite, events.infection[2:4])
    @test net.internal[1, 2] && net.internal[2, 3] && net.internal[1, 4]
    tree, nodes = generate(Tree, events, obs, net)
    @test findall(x -> x !== nothing, nodes) == [1, 3]
    @test sort(findleaves(tree)) == sort([nodes[1], nodes[3]])
    @test obs.infection == reports
    @test isfinite(replay(fit, chain).genetic)
    @test sum(replay(fit, chain)) ≈ last(chain.log_posterior)
    no_dates = EventObservations{SI}(fill(NaN, 4), samples)
    @test_throws ArgumentError generate(Tree, events, no_dates, net)
    no_sequences = EventObservations{SI}(reports, fill(nothing, 4))
    @test_throws ArgumentError Pathogen._sequence_data(events, no_sequences, net)
  end
end
