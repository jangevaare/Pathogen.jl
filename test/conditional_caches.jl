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
