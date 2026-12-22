using Statistics: cov

function resume_fixture(phylo; chains=1)
  sim, priors, extents, states = rng_fixture(SIR, phylo)
  simulate!(MersenneTwister(42), sim; tmax=50.0)
  obs = rng_observe(MersenneTwister(13), sim)
  mcmc = rng_mcmc(obs, sim, priors, extents, states)
  start!(MersenneTwister(77), mcmc, chains; attempts=25)
  @test length(mcmc.markov_chains) == chains
  return mcmc
end

function test_adaptation_samples(mc, count)
  @test Pathogen.OnlineStats.nobs(mc.Σrp) == count
  if count > 1
    draws = convert(Matrix{Float64}, mc.risk_parameters[2:count + 1])
    @test Pathogen.OnlineStats.value(mc.Σrp) ≈ cov(draws; dims=1) atol=1e-12
  end
  if mc.Σsm !== nothing
    @test Pathogen.OnlineStats.nobs(mc.Σsm) == count
    if count > 1
      draws = convert(Matrix{Float64}, mc.substitution_model[2:count + 1])
      @test Pathogen.OnlineStats.value(mc.Σsm) ≈ cov(draws; dims=1) atol=1e-12
    end
  end
end

function resume_covariances(mc)
  return map(Σ -> Σ === nothing ? nothing : copy(Σ), (mc.adapted_Σrp, mc.adapted_Σsm))
end

@testset "Serial continuation and frozen warmup" for phylo in (false, true)
  whole = resume_fixture(phylo)
  resumed = deepcopy(whole)
  a, b = StableRNG(9280), StableRNG(9280)
  network_options = phylo ? (DA_couple=true,) : (condition_on_network=true,)
  options = merge((adapt_cov=4, adapt_until=11, progress=false, event_batches=3), network_options)
  iterate!(a, whole, 19, 0.065; options...)

  mc = resumed.markov_chains[1]
  iterate!(b, resumed, 2, 0.065; options...)
  test_adaptation_samples(mc, 2)
  @test mc.adapted_Σrp === nothing
  @test mc.adapted_Σsm === nothing

  iterate!(b, resumed, 2, 0.065; options...)
  at_boundary = resume_covariances(mc)
  @test at_boundary[1] !== nothing && isposdef(at_boundary[1])
  if phylo
    @test at_boundary[2] !== nothing && isposdef(at_boundary[2])
  end

  iterate!(b, resumed, 3, 0.065; options...)
  test_adaptation_samples(mc, 7)
  @test isequal(resume_covariances(mc), at_boundary)

  iterate!(b, resumed, 1, 0.065; options...)
  at_eight = resume_covariances(mc)
  iterate!(b, resumed, 3, 0.065; options...)
  at_cutoff = resume_covariances(mc)
  test_adaptation_samples(mc, 11)
  @test at_cutoff[1] != at_eight[1]
  if phylo
    @test at_cutoff[2] != at_eight[2]
  end

  iterate!(b, resumed, 3, 0.065; options...)
  iterate!(b, resumed, 5, 0.065; options...)
  expected = whole.markov_chains[1]
  @test isequal(rng_snapshot(mc), rng_snapshot(expected))
  @test rand(copy(a), UInt64, 8) == rand(copy(b), UInt64, 8)
  @test isequal(resume_covariances(mc), at_cutoff)
  @test isequal(resume_covariances(expected), at_cutoff)
  test_adaptation_samples(mc, 11)
end

@testset "Fixed proposal continuation" for phylo in (false, true)
  whole = resume_fixture(phylo)
  resumed = deepcopy(whole)
  a, b = StableRNG(301), StableRNG(301)
  options = (adapt_cov=0, adapt_until=4, progress=false)
  iterate!(a, whole, 7, 0.1; options...)
  iterate!(b, resumed, 3, 0.1; options...)
  iterate!(b, resumed, 4, 0.1; options...)
  mc = resumed.markov_chains[1]
  @test isequal(rng_snapshot(mc), rng_snapshot(whole.markov_chains[1]))
  @test rand(copy(a), UInt64, 8) == rand(copy(b), UInt64, 8)
  test_adaptation_samples(mc, 0)
  @test mc.adapted_Σrp === nothing
  @test mc.adapted_Σsm === nothing
end

@testset "Repeated risk and substitution draws yield valid proposal covariances" for phylo in (false, true)
  mcmc = resume_fixture(phylo)
  mc = mcmc.markov_chains[1]
  dimension = length(mc.risk_parameters[1])
  # Large proposals produce out-of-support candidates while the chain visits
  # repeated values. Its empirical covariance has no positive eigenvalues.
  Σrp = Matrix{Float64}(I, dimension, dimension) * 1e100
  covariances = phylo ? (Σrp, fill(1e100, 1, 1)) : (Σrp,)
  opts = (adapt_cov=2, adapt_until=2, event_batches=0, progress=false)
  iterate!(StableRNG(20), mcmc, 2, covariances..., 0.1; opts...)
  risk = convert(Matrix{Float64}, mc.risk_parameters)
  @test all(risk[1, :] == risk[i, :] for i in axes(risk, 1))
  @test mc.adapted_Σrp !== nothing && isposdef(mc.adapted_Σrp)
  if phylo
    substitution = convert(Matrix{Float64}, mc.substitution_model)
    @test all(substitution[1, :] == substitution[i, :] for i in axes(substitution, 1))
    @test mc.adapted_Σsm !== nothing && isposdef(mc.adapted_Σsm)
  end
  test_adaptation_samples(mc, 2)
end

@testset "Distributed continuation preserves each chain RNG" for phylo in (false, true),
                                                                interval in (0, 4)
  @test nprocs() > 1
  whole = resume_fixture(phylo; chains=2)
  resumed = deepcopy(whole)
  a, b = StableRNG(11235), StableRNG(11235)
  options = (adapt_cov=interval, adapt_until=9, progress=false, event_batches=3)
  iterate!(a, whole, 13, 0.065; options...)
  iterate!(b, resumed, 4, 0.065; options...)
  iterate!(b, resumed, 3, 0.065; options...)
  iterate!(b, resumed, 2, 0.065; options...)
  at_cutoff = resume_covariances.(resumed.markov_chains)
  iterate!(b, resumed, 4, 0.065; options...)

  @test rand(copy(a), UInt64, 8) == rand(copy(b), UInt64, 8)
  @test isequal(at_cutoff, resume_covariances.(resumed.markov_chains))
  @test isequal(rng_snapshot.(whole.markov_chains), rng_snapshot.(resumed.markov_chains))
  for (expected, actual) in zip(whole.markov_chains, resumed.markov_chains)
    @test rand(copy(expected.chain_rng), UInt64, 8) == rand(copy(actual.chain_rng), UInt64, 8)
    @test isequal(resume_covariances(expected), resume_covariances(actual))
    test_adaptation_samples(actual, interval == 0 ? 0 : 9)
  end
end

@testset "Replacing the risk step" for mode in (:marginal, :conditional, :phylo)
  m = resume_fixture(mode == :phylo)
  mc = m.markov_chains[1]
  move = mode == :conditional ? SIRTimeGibbs() : 0.1
  options = mode == :phylo ? (split_parameters=true,) : NamedTuple()
  initial = convert(Vector{Float64}, mc.risk_parameters[1])
  function risk_step(rng, score, x)
    rp = mc.risk_parameters[end]
    ll = Pathogen.loglikelihood(rp, m.risk_functions, mc.events[end], m.population, m.starting_states)[1]
    expected = ll + Pathogen.logprior(rp, m.risk_priors)
    mode == :marginal || (expected += sum(mc.network_logprobabilities))
    proposal = x .+ 0.001 .* randn(rng, length(x))
    proposed = score(proposal)
    current = score(x)  # The last probe need not be the returned point.
    @test current ≈ expected
    return log(rand(rng)) <= proposed - current ? proposal : x
  end
  rng = StableRNG(592)
  iterate!(rng, m, 5, move; risk_update=risk_step, progress=false, options...)
  @test Pathogen.OnlineStats.nobs(mc.Σrp) == 0
  @test convert(Vector{Float64}, mc.risk_parameters[1]) == initial
  @test convert(Vector{Float64}, mc.risk_parameters[end]) != initial
  @test mc.log_posterior ≈ [reference_joint_score(mc, m, i) for i in eachindex(mc.events)]
  bad = (rng, score, x) -> fill(-1.0, length(x))
  @test_throws ArgumentError iterate!(rng, m, 1, move; risk_update=bad, options...)
  @test length(mc) == 5
end

@testset "One-pass continuation uses private streams across recording intervals" begin
  for phylo in (true, false)
    whole = resume_fixture(phylo)
    chunks = deepcopy(whole)
    options = (progress=false,adapt_cov=2,adapt_until=3,distributed=false)
    iterate!(whole,6,0.08;options...)
    iterate!(chunks,2,0.08;options...,save_every=0)
    iterate!(chunks,4,0.08;options...,save_every=2)
    a,b = first(whole.markov_chains), first(chunks.markov_chains)
    @test a.current.score ≈ b.current.score
    @test !Pathogen._state_changed(a.current,b.current)
    @test rand(copy(a.chain_rng)) == rand(copy(b.chain_rng))
    @test b.saved_sweeps == [0,4,6]
  end
end
