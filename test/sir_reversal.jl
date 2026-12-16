struct ReversalTestRNG <: AbstractRNG
  recipient::Int
end
Random.rand(rng::ReversalTestRNG) = 0.5
Random.rand(rng::ReversalTestRNG, ids::Vector{Int}) = rng.recipient in ids ? rng.recipient : error("Bad ID")

@testset "A reversal leaves the dated branching pattern and samples intact" begin
  # 2 infects 3 and 4 before it infects 5. Both 2 and 5 transmit later.
  e = Events{SIR}([-Inf,1.,2.,3.,4.,5.,6.], collect(8.0:14.0))
  original = [0,1,2,2,2,2,5]
  net = Pathogen._parents_network(original)
  seq = [RNASeq(i % 2 == 0 ? "ACGU" : "AUGU") for i in 1:7]
  obs = EventObservations{SIR}([-Inf,5.5,2.4,4.5,6.2,5.4,6.5], e.removal .+ 0.5, seq)
  extents = EventExtents{SIR}(6.0, 1.0)
  pop = Population(DataFrame(x=ones(7)), ones(7,7))
  rf = RiskFunctions{SIR}(_zero, perf_one, perf_distance_pair, perf_one, perf_one)
  priors = RiskPriors{SIR}((UnivariateDistribution[] for _ in 1:5)...)
  m = MCMC(obs, extents, pop, [State_I; fill(State_S,6)], rf, priors, JC69abs,
           UnivariateDistribution[Uniform(0.0,1.0)])
  rp = RiskParameters{SIR}((Float64[] for _ in 1:5)...)
  rates = Pathogen._sir_rates(rf, rp, pop, e)
  sm = JC69(0.4)
  score = Pathogen._sequence_score(m, e, net, sm, Pathogen._BlockStats())
  @test isfinite(score)
  s = Pathogen._Current{SIR}(e, net, rp, sm, 0.0, score, 0.0, zeros(7))
  @test Pathogen._sir_reversal_logratio(e, original, obs, extents, rates, 5) == 0
  @test Pathogen._sir_reversal_logratio(e, original, obs, extents, rates, 2) == -Inf
  late = copy(e)
  late.infection[6] = late.infection[5]
  @test Pathogen._sir_reversal_logratio(late, original, obs, extents, rates, 5) == -Inf
  obs.infection[2] = e.infection[5]
  @test Pathogen._sir_reversal_logratio(e, original, obs, extents, rates, 5) == -Inf
  obs.infection[2] = 5.5
  stats = Pathogen._BlockStats()
  Pathogen._sir_reversals!(ReversalTestRNG(5), s, m, rates, collect(2:7), 1, stats)
  @test stats.sequence_calls == stats.info.reversals_kept == 1
  @test s.sequence ≈ score
  @test s.events.infection == [-Inf,4.,2.,3.,1.,5.,6.]
  @test s.events.removal == e.removal
  @test [Pathogen._diagnostic_parent(s.network,k) for k in 1:7] == [0,5,5,5,1,2,5]
  tree, data = Pathogen._tree_data(m, e, net)
  flipped, new_data = Pathogen._tree_data(m, s.events, s.network)
  @test tree.branches == flipped.branches
  @test data == new_data
  Pathogen._sir_reversals!(ReversalTestRNG(2), s, m, rates, collect(2:7), 1, stats)
  @test s.network.internal == net.internal
  @test s.events.infection == e.infection == [-Inf,1.,2.,3.,4.,5.,6.]
  @test_throws ArgumentError SIRTimeGibbs(reversals=-1)
end

@testset "Reversals resume and save a fresh joint score" for phylo in (false, true)
  whole = resume_fixture(phylo)
  parts = deepcopy(whole)
  a, b = StableRNG(178), StableRNG(178)
  sampler = EpidemicSampler(event_times=SIRTimeGibbs(link_rate=0.0, reversals=20))
  opts = (adapt_cov=4, adapt_until=8, progress=false)
  iterate!(a, whole, 17, sampler; opts...)
  iterate!(b, parts, 6, sampler; opts...)
  iterate!(b, parts, 11, sampler; opts...)
  mc = whole.markov_chains[1]
  @test isequal(rng_snapshot(mc), rng_snapshot(parts.markov_chains[1]))
  @test rand(a) == rand(b)
  @test all(i -> isapprox(reference_joint_score(mc, whole, i), mc.log_posterior[i];
                          atol=1e-8), eachindex(mc.events))
  for record in mc.statistics
    info = record.events.info
    @test info.reversals_kept <= info.reversal_accepted <= info.reversal_proposals == 20
    @test info.reversal_accepted + info.reversal_support_failures <= 20
  end
end
