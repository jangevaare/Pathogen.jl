@testset "A parameter update can select an earlier evaluation" begin
  # The rejected replay needs two acquisitions in a known order. Simulating
  # until a time limit can leave just one, even with a fixed seed.
  sim, priors, extents, states = rng_fixture(SIR, false)
  obs = EventObservations{SIR}([-Inf, 1.0, 2.0, NaN, NaN], [3.0, 4.0, 5.0, NaN, NaN])
  m = rng_mcmc(obs, sim, priors, extents, states)
  start!(StableRNG(77), m; attempts=4)
  @test length(m.markov_chains) == 1
  mc = m.markov_chains[1]
  w = Pathogen._sweep_work(m)
  stats = Pathogen._BlockStats()
  s = Pathogen._current(mc, w, stats)
  score = Pathogen._RiskScore(w, s, true, stats, nothing)
  a, b = [0.8, 1.2, 0.7, 0.4], [1.1, 2.1, 1.2, 0.6]
  first_candidate = score(a)
  @test isfinite(first_candidate) && isfinite(score(b))
  @test Pathogen._accept_risk!(score, a)
  @test first_candidate == s.epidemic + sum(s.terms)
  @test convert(Vector{Float64}, s.risk) == a
  @test w.rates_current

  # Overwrite the replay buffers with a different ordering and reject it.
  rejected = copy(s.events)
  i, j = 2, 3
  @test rejected.infection[i] < rejected.infection[j]
  for times in (rejected.infection, rejected.removal)
    times[i], times[j] = times[j], times[i]
  end
  Pathogen._replay!(w, s.risk, rejected, stats)
  @test !w.rates_current
  tr, tx = Pathogen._current_rates!(s, w, stats)
  actual, fresh, expected = Pathogen.loglikelihood(s.risk, m.risk_functions,
      s.events, m.population, m.starting_states)
  @test tx == expected
  @test tr.internal == fresh.internal
  @test tr.external == fresh.external
  @test s.terms ≈ Pathogen._parent_terms(m, s.network, fresh, expected)
  @test s.epidemic ≈ actual + Pathogen.logprior(s.risk, m.risk_priors)
end

@testset "A reused sampler buffer cannot change saved diagnostics" begin
  buffer = [1, 2]
  result = (accepted=nothing, state=buffer, info=(counts=buffer,))
  stats = Pathogen._BlockStats()
  state = Pathogen._record_step!(stats, result, true)
  state[1] = 3
  @test stats.info.counts == [1, 2]
end

@testset "A substitution workspace belongs to one fixed tree" begin
  m = resume_fixture(true)
  w = Pathogen._sweep_work(m)
  stats = Pathogen._BlockStats()
  s = Pathogen._current(m.markov_chains[1], w, stats)
  score = Pathogen._SubstitutionScore(s, w, stats, nothing, nothing, -Inf, -Inf)
  tree, data = Pathogen._tree_data(m, s.events, s.network)
  workspace = nothing
  for rate in (0.03, 0.08, 0.05, 0.03)
    sm = JC69(rate)
    fresh = Pathogen.PhyloModels.loglikelihood(tree, sm, data)
    @test score([rate]) ≈ fresh + Pathogen.logprior(sm, m.substitution_model_prior)
    workspace === nothing && (workspace = score.tree_data[1])
    @test score.tree_data[1] === workspace
  end
  @test Pathogen._accept_substitution!(score, [0.08])
  @test s.sequence ≈ Pathogen.PhyloModels.loglikelihood(tree, JC69(0.08), data)
  @test stats.sequence_calls == 5
end

struct BatchTestRNG <: AbstractRNG
  uniforms::Vector{Float64}
end
Random.rand(rng::BatchTestRNG) = popfirst!(rng.uniforms)

@testset "Only the sequence ratio corrects a reversible SIR proposal" begin
  obs = EventObservations{SIR}([-Inf, 2.0], [4.5, 6.5], [RNASeq("AAAA"), RNASeq("AAAA")])
  extents = EventExtents{SIR}(2.0, 1.0)
  pop = Population(DataFrame(x=ones(2)), ones(2,2))
  rf = RiskFunctions{SIR}(_zero, perf_one, perf_distance_pair, perf_one, perf_one)
  priors = RiskPriors{SIR}((UnivariateDistribution[] for _ in 1:5)...)
  m = MCMC(obs, extents, pop, [State_I, State_S], rf, priors, JC69abs,
           UnivariateDistribution[Uniform(0.0, 1.0)])
  e = Events{SIR}([-Inf, 1.0], [4.0, 6.0])
  rp = RiskParameters{SIR}((Float64[] for _ in 1:5)...)
  net = TransmissionNetwork([true,false], Bool[0 1; 0 0])
  sm = JC69(0.1)
  children, rates = Pathogen._children(net), Pathogen._sir_rates(rf,rp,pop,e)
  line = Pathogen._sir_line!(Pathogen._SIRLine(2), rates, e, extents, obs, net, children, [2])
  @test length(line.segments) == 1
  # An earlier infection makes identical sequences less likely in this fixture.
  candidate = copy(e)
  candidate.infection[2] += Pathogen._sir_displacement(BatchTestRNG([0.98]), line)
  @test 0 < candidate.infection[2] < 1
  sequence(dates) = Pathogen._sequence_score(m, dates, net, sm, Pathogen._BlockStats())
  initial, proposed = sequence(e), sequence(candidate)
  probability = exp(proposed-initial)
  @test 0 < probability < 1
  for (u, accept) in ((probability/2, true), ((probability+1)/2, false))
    s = Pathogen._Current{SIR}(e, net, rp, sm, 0.0, initial, 0.0, zeros(2))
    draws = BatchTestRNG([0.98, u])
    stats = Pathogen._BlockStats()
    Pathogen._sir_batch!(draws, s, Pathogen._sweep_work(m), rates, children, line, [[2]], stats)
    @test isempty(draws.uniforms)
    @test stats.proposals == stats.sequence_calls == 1
    @test stats.accepted == stats.changes == Int(accept)
    @test s.events.infection == (accept ? candidate.infection : e.infection)
    @test s.sequence == (accept ? proposed : initial)
    @test s.network === net && e.infection[2] == 1
  end
  # The first finite event determines where an initial sequence is placed.
  removed = copy(e)
  removed.removal[1] = 4.25
  @test Pathogen._same_tree_dates(e, removed)
  removed.removal[1] = 0.5
  @test !Pathogen._same_tree_dates(e, removed)
  obs.seq[2] = nothing
  @test_throws ArgumentError Pathogen._tree_data(m, e, net)
end
