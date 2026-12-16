@testset "One-pass conventional ILM from simulation to sources" for S in (SI, SIR, SEI, SEIR)
  original, priors, extents, states = rng_fixture(S, false)
  pop, rf, rp = original.population, original.risk_functions, original.risk_parameters
  sim = Simulation(ContinuousTimeILM, pop, states, rf, rp)
  @test sim isa Simulation{S,ContinuousTimeILM}
  @test sim.transmission_rates === sim.transmission_network === nothing
  simulate!(MersenneTwister(66), sim; tmax=50.0)
  # The dense reference reconstructs the starting and subsequent hazards
  # independently of the on-demand calculation.
  n = length(states)
  args = (rp, rf, sim.events, pop, states)
  work = Pathogen.LikelihoodWorkspace(S, n, ContinuousTimeILM)
  ll, tr, tx = Pathogen.loglikelihood(args...; workspace=work)
  @test tr === tx === nothing
  @test ll ≈ perf_reference_ll(sim)
  @test ll ≈ Pathogen.loglikelihood(args...)[1]
  @test isempty(work.transmissions)
  @test Pathogen._proposal_cache!(work, n) === nothing
  @test work.proposal_cache === work.transmission_rates === nothing

  obs = rng_observe(MersenneTwister(28), sim)
  @test obs isa EventObservations{S,ContinuousTimeILM}
  matrix = convert(Matrix{Float64}, obs)
  @test EventObservations{S}(ContinuousTimeILM, matrix) isa typeof(obs)
  @test EventObservations{S}(matrix) isa EventObservations{S,TNILM}
  fit = MCMC(obs, extents, pop, states, rf, priors)
  @test Pathogen._model_only(fit) isa MCMC{S,ContinuousTimeILM}
  @test_throws ArgumentError MCMC(obs, extents, pop, states, rf, priors;
                                  tnprior=TNPrior(ones(n), ones(n, n)))
  start!(MersenneTwister(79), fit; attempts=30)
  mc = first(fit.markov_chains)
  @test mc.transmission_network === mc.network_logprobabilities === nothing
  @test_throws ArgumentError iterate!(fit, 1, 0.1; condition_on_network=true, progress=false)
  @test_throws ArgumentError iterate!(fit, 1, SIRTimeGibbs(); progress=false)
  @test_throws ArgumentError TransmissionNetworkPosterior(mc)
  rng = MersenneTwister(16)
  iterate!(rng, fit, 5, 0.05; event_batches=2, adapt_cov=3, adapt_until=4, progress=false)
  frozen = copy(mc.adapted_Σrp)
  iterate!(rng, fit, 3, 0.05; event_batches=2, adapt_cov=3, adapt_until=4, progress=false)
  @test mc.adapted_Σrp == frozen
  probe = (rng, logdensity, x) -> begin
    @test isfinite(logdensity(x))
    @test logdensity(-x) == -Inf
    x
  end
  iterate!(rng, fit, 1, 0.05; risk_update=probe, progress=false)
  @test length(mc) == 9
  @test mc.network_logprobabilities === mc.transmission_network === nothing
  @test summary(fit; burnin=1) isa DataFrame
  @test mc.log_posterior ≈ [sum(replay(fit, mc, k)) for k in eachindex(mc.events)]
  @test replay(fit, mc).source == 0.0
  @test replay(fit, mc).genetic == 0.0
  @test mc.log_posterior[end] == mc.log_base_posterior
  for k in eachindex(mc.events)
    p = mc.risk_parameters[k]
    score = Pathogen.logprior(p, priors) + Pathogen.loglikelihood(p, rf, mc.events[k], pop, states)[1]
    @test score ≈ mc.log_posterior[k]
  end
  posterior = source_probabilities(fit; burnin=1, thin=2)
  @test posterior.external[1] == 1.0
  @test sum(posterior) ≈ count(x -> !isnan(x), obs.infection)
  net = sample_sources(rng, fit, mc, 2)
  @test sum(net) ≈ sum(posterior)
  @test all(net.internal .<= (posterior.internal .> 0))
  @test mc.transmission_network === nothing
end

@testset "Conventional work and worker streams" begin
  w1 = Pathogen.LikelihoodWorkspace(SIR, 100, ContinuousTimeILM)
  w2 = Pathogen.LikelihoodWorkspace(SIR, 1000, ContinuousTimeILM)
  @test Base.summarysize(w2) < 12 * Base.summarysize(w1)
  pop = Population(DataFrame(id=1:2))
  rf = RiskFunctions{SI}(_constant, _one, perf_pair, _one)
  rp = RiskParameters{SI}([0.9], Float64[], [1.0], Float64[])
  sim = Simulation(ContinuousTimeILM, pop, rf, rp)
  rng = MersenneTwister(91)
  reference = copy(rng)
  e = Pathogen.generate(reference, Pathogen.Event, sim.event_rates, 0.0)
  simulate!(rng, sim; nmax=1)
  @test sim.time == e.time
  @test rand(rng) == rand(reference) # No draw for a source, even with spark-only pressure.

  original, priors, extents, states = rng_fixture(SIR, false)
  sim = Simulation(ContinuousTimeILM, original.population, states,
                   original.risk_functions, original.risk_parameters)
  simulate!(MersenneTwister(452), sim; tmax=100.0)
  obs = rng_observe(MersenneTwister(177), sim)
  fit = MCMC(obs, extents, sim.population, states, sim.risk_functions, priors)
  start!(MersenneTwister(177), fit, 2; attempts=30)
  @test length(fit.markov_chains) == 2
  split = deepcopy(fit)
  a, b = MersenneTwister(82), MersenneTwister(82)
  iterate!(a, fit, 6, 0.05; adapt_cov=0, progress=false)
  iterate!(b, split, 2, 0.05; adapt_cov=0, progress=false)
  iterate!(b, split, 4, 0.05; adapt_cov=0, progress=false)
  for (whole, resumed) in zip(fit.markov_chains, split.markov_chains)
    @test resumed.transmission_network === nothing
    @test whole.log_posterior == resumed.log_posterior
    @test isequal(convert(Matrix{Float64}, whole.events), convert(Matrix{Float64}, resumed.events))
    @test convert(Matrix{Float64}, whole.risk_parameters) == convert(Matrix{Float64}, resumed.risk_parameters)
  end
  original_chains = copy(fit.markov_chains)
  @test isempty(Pathogen._model_only(fit).markov_chains)
  start!(MersenneTwister(178), fit, 2; attempts=10)
  @test fit.markov_chains[1:2] == original_chains
  @test length.(fit.markov_chains) == [6, 6, 0, 0]
  @test all(chain -> chain.transmission_network === nothing, fit.markov_chains)
end
