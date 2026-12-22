@testset "One-pass and user-defined courses share the saved state" begin
  for family in (ILM, TNILM, PhyloILM)
    original, priors, bounds, states = rng_fixture(SIR, family === PhyloILM)
    args = (original.population, states, original.risk_functions, original.risk_parameters)
    sim = family === PhyloILM ? Simulation(family, args..., JC69(0.05)) : Simulation(family, args...)
    simulate!(StableRNG(665), sim; tmax=12.0)
    @test sim isa Simulation{SIR,family}
    h = sim.history
    @test h isa History && length(h) == sim.iterations
    @test sim.model isa EpidemicModel{family}
    if family === PhyloILM
      # The simulation has a clock, but sequence data arrive in observe.
      @test_throws ArgumentError replay(sim.model, h, sim.parameters; sources=sim.sources)
    else
      @test isfinite(replay(sim.model, h, sim.parameters; sources=sim.sources).epidemic)
    end
    obs = rng_observe(StableRNG(123), sim)
    fit = rng_mcmc(obs, sim, priors, bounds, states)
    start!(StableRNG(215), fit; attempts=25)
    @test fit isa MCMC{SIR,family}
    @test fit.problem isa Pathogen.InferenceProblem
    @test fit.model isa EpidemicModel{family}
    @test fit.model.observations === bounds
    @test fit.evidence.data === obs
    @test fit.model.conditioning === :legacy
    other = deepcopy(fit)
    rng = StableRNG(66)
    iterate!(rng, fit, 3, 0.08; save_every=2, adapt_cov=2, adapt_until=5, progress=false)
    iterate!(rng, fit, 4, 0.08; save_every=2, adapt_cov=2, adapt_until=5, progress=false)
    iterate!(StableRNG(66), other, 7, 0.08; adapt_cov=2, adapt_until=5, progress=false)
    chain = first(fit.markov_chains)
    @test chain isa MarkovChain{SIR,family}
    @test length(chain) == 7
    @test chain.saved_sweeps == [0, 2, 4, 6]
    @test chain.log_posterior == first(other.markov_chains).log_posterior[1:2:7]
    @test sim.state isa EpidemicState
    @test chain.current.state isa EpidemicState
    @test chain.current.score ≈ replay(fit, chain.current.state)
    @test logtarget(chain.current.score) ≈ sum(replay(fit, chain.current))
    @test sum(chain.current.score) ≈ sum(first(other.markov_chains).current.score)
    @test isempty(Pathogen._checkpoint(chain).draws)
    @test all(chain.draws) do draw
      ref = replay(fit, draw)
      draw.history isa History && (draw.sources === nothing) == (family === ILM) &&
      all(k -> isapprox(getproperty(draw.score, k), getproperty(ref, k); atol=1e-9), fieldnames(HistoryScore))
    end
    @test first(chain.draws).history.events == History(first(chain.events)).events
    @test chain.events[end].infection !== Pathogen._stored_history(chain.current).infection
    @test convert(Matrix{Float64}, chain.risk_parameters) isa Matrix
    @test convert(Matrix{Float64}, chain.events) isa Matrix
    @test summary(fit; burnin=1) isa DataFrame
    rows = history_draws(fit, 2; time=2.0)
    @test rows.sweep == [2, 4, 6]
    @test rows.state == [state_at(e, 2, 2.0) for e in chain.events[2:end]]
    @test rows.log_posterior == chain.log_posterior[2:end]
    @test rows.Ωs₁ == [p.susceptibility[1] for p in chain.risk_parameters[2:end]]
    @test all(ismissing, history_draws(fit, 1).first_time)  # Already infectious at entry.
    @test source_probabilities(fit, 1).occurrence == 0
    @test source_probabilities(fit, 2; episode=2).probabilities === missing
    posterior = source_probabilities(fit, 2)
    @test posterior.occurrence == mean(history_draws(fit, 2).acquired)
    if posterior.occurrence > 0
      @test sum(values(posterior.probabilities)) ≈ 1
    end
    links = sample_sources(StableRNG(93), fit, last(chain.draws))
    @test length(links) == length(collect(acquisitions(last(chain.draws).history)))
    if family === PhyloILM
      @test links == last(chain.draws).sources
      @test links !== last(chain.draws).sources
      clock = first(propertynames(last(chain.substitution_model)))
      @test rows[!, clock] == [getproperty(s, clock) for s in chain.substitution_model[2:end]]
    elseif family === ILM
      view = source_probabilities(fit; burnin=1)
      if posterior.occurrence > 0
        @test get(posterior.probabilities, (1, 0), 0.0) ≈ view.internal[1,2]
      end
    end
  end
end

@testset "Restart between the retained draws on a graph" begin
  population = Population(DataFrame(id=1:2))
  for family in (ILM, TNILM)
    model = EpidemicModel(family, SIR, population, [:I, :S], (0, 4),
                           (infection=SourceRates(0.2, ones(2, 2)), removal=0.25))
    sim = simulate!(StableRNG(313), Simulation(model))
    @test sim isa Simulation{DiseaseGraph,family}
    fit = MCMC(model)
    @test fit isa MCMC{DiseaseGraph,family}
    start!(StableRNG(345), fit, 2)
    whole = deepcopy(fit)
    iterate!(fit, 4; save_every=0)
    iterate!(fit, 6; save_every=3, distributed=true)
    iterate!(whole, 10)
    for (mc, other) in zip(fit.markov_chains, whole.markov_chains)
      @test mc isa MarkovChain{DiseaseGraph,family}
      @test mc.saved_sweeps == [0, 6, 9]
      @test mc.log_posterior == other.log_posterior[[1, 7, 10]]
      @test mc.current.history.events == other.current.history.events
      @test mc.current.sources == other.current.sources
      @test mc.current.score == other.current.score
      @test sum(replay(fit, mc)) ≈ last(mc.log_posterior)
      @test isempty(Pathogen._checkpoint(mc).draws)
    end
    @test history_draws(fit, 1; burnin=1).sweep == [6, 9, 6, 9]
    @test_throws ArgumentError iterate!(fit, 1; save_every=-1)
  end
end

@testset "Serial and worker schedules can continue the same one-pass fit" begin
  for family in (ILM, TNILM, PhyloILM)
    original, priors, bounds, states = rng_fixture(SIR, family === PhyloILM)
    args = (original.population, states, original.risk_functions, original.risk_parameters)
    sim = family === PhyloILM ? Simulation(family, args..., JC69(0.05)) : Simulation(family, args...)
    simulate!(StableRNG(814), sim; tmax=10.0)
    obs = rng_observe(StableRNG(815), sim)
    fit = rng_mcmc(obs, sim, priors, bounds, states)
    parallel = deepcopy(fit)
    start!(StableRNG(816), fit, 2; distributed=false, attempts=25, progress=false)
    start!(StableRNG(816), parallel, 2; distributed=true, attempts=25, progress=false)
    settings = (adapt_cov=3, adapt_until=4, save_every=2, progress=false)
    a, b = StableRNG(817), StableRNG(817)
    iterate!(a, fit, 7, 0.04; distributed=false, settings...)
    iterate!(b, parallel, 3, 0.04; distributed=true, settings...)
    iterate!(b, parallel, 4, 0.04; distributed=false, settings...)
    @test length(fit.markov_chains) == length(parallel.markov_chains) == 2
    for (left, right) in zip(fit.markov_chains, parallel.markov_chains)
      @test left.saved_sweeps == right.saved_sweeps == [0, 2, 4, 6]
      @test isequal(rng_snapshot(left), rng_snapshot(right))
      @test left.current.score == right.current.score
      @test left.adapted_Σrp == right.adapted_Σrp
      @test rand(copy(left.chain_rng)) == rand(copy(right.chain_rng))
      @test sum(right.current.score) ≈ sum(replay(parallel, right.current))
    end
  end
end
