struct ExchangeTestRNG <: AbstractRNG
  uniforms::Vector{Float64}
end
Random.rand(rng::ExchangeTestRNG, ids::Vector{Int}) = 2 in ids ? 2 : error("Missing recipient")
Random.rand(rng::ExchangeTestRNG) = popfirst!(rng.uniforms)

@testset "Two sources can exchange children without exchanging dates" begin
  @test_throws ArgumentError ParentMove(exchanges=-1)
  @test_throws ArgumentError ParentMove(coupled=true, exchanges=1)
  parents = [0,1,1,2,1,3,0,-1]
  rates = Pathogen.TransmissionRates(zeros(8), ones(8,8))
  rates.internal[2,5] = 0.0
  prior = TNDistribution(ones(8), ones(8,8))
  prior.internal[2,3] = 0.0
  eligible(p, k, pr) = Pathogen._exchange_candidates!(Int[], p, k, rates, pr)
  @test eligible(parents, 2, prior) == [4]
  @test eligible(parents, 7, nothing) == Int[]
  rates.internal[2,5] = 1.0
  candidates = eligible(parents, 2, nothing)
  @test candidates == [3,4,5]
  for subset in ([3,4], [3,5], [4,5], candidates)
    changed = copy(parents)
    Pathogen._exchange_sources!(changed, 2, subset)
    @test count(changed .!= parents) == length(subset)
    @test eligible(changed, 2, nothing) == candidates
    @test changed[2] == 1
    Pathogen._exchange_sources!(changed, 2, subset)
    @test changed == parents
  end
end

@testset "An exchange uses every source weight and the new tree" begin
  e = Events{SIR}([-Inf,1.,2.,3.], collect(8.0:11.0))
  net = Pathogen._parents_network([0,1,1,2])
  proposed = Pathogen._parents_network([0,1,2,1])
  sequences = [RNASeq(x) for x in ("AAAA","AAAA","AGAA","AACA")]
  obs = EventObservations{SIR}([-Inf,1.4,2.2,3.2], e.removal .+ 0.5, sequences)
  pairs = ones(4,4)
  pairs[1,3], pairs[2,4] = 5.0, 6.0
  pop = Population(DataFrame(x=ones(4)), pairs)
  rf = RiskFunctions{SIR}(_zero, perf_one, perf_distance_pair, perf_one, perf_one)
  priors = RiskPriors{SIR}((UnivariateDistribution[] for _ in 1:5)...)
  states = [State_I; fill(State_S,3)]
  m = MCMC(obs, EventExtents{SIR}(1.0,1.0), pop, states, rf, priors, JC69abs,
           UnivariateDistribution[Uniform(0.0,1.0)])
  rp = RiskParameters{SIR}((Float64[] for _ in 1:5)...)
  sm = JC69(0.4)
  ll, tr, ids = Pathogen.loglikelihood(rp, rf, e, pop, states)
  terms = Pathogen._parent_terms(m, net, tr, ids)
  alt = Pathogen._parent_terms(m, proposed, tr, ids)
  @test sum(alt) - sum(terms) ≈ -log(30)
  score = Pathogen._sequence_score(m, e, net, sm, Pathogen._BlockStats())
  new_score = Pathogen._sequence_score(m, e, proposed, sm, Pathogen._BlockStats())
  probability = exp(new_score - score) / 30
  @test 0 < probability < 1
  for (draws, decisions) in (([probability * 1.01], 0),
                             ([probability * 1.01, probability * 0.99], 1),
                             ([probability * 0.99, 0.5], 2))
    current = Pathogen._Current{SIR}(e, net, rp, sm, ll, score, 0.0, terms)
    rng, stats = ExchangeTestRNG(copy(draws)), Pathogen._BlockStats()
    Pathogen._exchange_parents!(rng, current, m, tr, ids, length(draws), stats)
    @test isempty(rng.uniforms)
    @test stats.info.exchange_accepted == stats.changes == decisions
    @test stats.info.exchange_reassignments == 2 * decisions
    @test stats.info.exchange_proposals == stats.sequence_calls == length(draws)
    @test current.network.internal == (isodd(decisions) ? proposed : net).internal
    @test current.terms == (isodd(decisions) ? alt : terms)
    @test current.sequence == (isodd(decisions) ? new_score : score)
    @test current.events === e && current.epidemic == ll
    @test Pathogen._source(3,net) == 1
  end
end

@testset "Repeated parent exchanges resume at the same draw" begin
  whole = resume_fixture(true)
  partial = deepcopy(whole)
  a, b = StableRNG(779), StableRNG(779)
  sampler = EpidemicSampler(transmission_network=ParentMove(proposals=3, exchanges=12),
                             event_times=SIRTimeGibbs(link_rate=1.0, reversals=4))
  opts = (adapt_cov=4, adapt_until=8, progress=false)
  iterate!(a, whole, 16, sampler; opts...)
  iterate!(b, partial, 6, sampler; opts...)
  iterate!(b, partial, 10, sampler; opts...)
  mc = whole.markov_chains[1]
  @test isequal(rng_snapshot(mc), rng_snapshot(partial.markov_chains[1]))
  @test rand(a) == rand(b)
  @test all(i -> isapprox(reference_joint_score(mc, whole, i), mc.log_posterior[i];
                          atol=1e-8), eachindex(mc.events))
  for record in mc.statistics
    info = record.network.info
    @test info.exchange_accepted <= info.exchange_proposals <= info.exchange_attempts == 12
    @test info.exchange_proposals + 3 == record.network.proposals
    @test info.exchange_reassignments >= 2 * info.exchange_accepted
  end
end
