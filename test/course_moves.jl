struct InterruptReportMove end
Pathogen.apply_move(rng, ::InterruptReportMove, problem, draw, work) = error("Interrupted extra move")

@testset "Apply graph moves to one-pass observations" begin
  for family in (ILM, TNILM, PhyloILM)
    original, priors, bounds, states = rng_fixture(SEIR, family === PhyloILM)
    args = (original.population, states, original.risk_functions, original.risk_parameters)
    sim = family === PhyloILM ? Simulation(family, args..., JC69(0.05)) : Simulation(family, args...)
    simulate!(StableRNG(665), sim; tmax=12.0)
    obs = rng_observe(StableRNG(123), sim)
    fit = rng_mcmc(obs, sim, priors, bounds, states)
    start!(StableRNG(215), fit; attempts=25)
    chain = first(fit.markov_chains)
    before = copy(first(chain.events))
    linked = (LinkedShift(0.15), PairTimeMove(:gap;linked=true),
              ReverseTransmission(), SubtreeMove(width=0.1))
    moves = family === ILM ? (EventTimeGibbs(), map(WithSources, linked)...) :
            (EventTimeGibbs(), linked..., ResampleSources())
    options = family === PhyloILM ? (split_parameters=true,) : NamedTuple()
    rng = StableRNG(725)
    iterate!(rng, fit, 8, 0.1; event_batches=0, extra_moves=moves, progress=false, options...)
    @test any(draw -> draw.history.events != first(chain.draws).history.events, chain.draws)
    @test isequal(convert(Matrix{Float64}, before), convert(Matrix{Float64}, first(chain.events)))
    @test family === ILM ? chain.network_logprobabilities === nothing :
          sum(chain.network_logprobabilities) ≈ chain.current.score.source
    if count(isfinite,obs.infection) >= 2
      pair = sampling_plan(fit;strategy=:linked)
      @test length(pair.options.extra_moves) == 3
      @test (first(pair.options.extra_moves) isa WithSources) == (family === ILM)
      iterate!(rng,fit,3,pair;progress=false)
      iterate!(rng,fit,3,sampling_plan(fit;strategy=:paired);progress=false)
      ids = findall(i -> states[i] === State_S && isfinite(obs.infection[i]),eachindex(states))
      order = InferenceQuestion(:order,ids[1],ids[2])
      focus = sampling_plan(fit,order;strategy=:focused)
      @test length(focus.options.extra_moves) == 5
      iterate!(rng,fit,3,focus;progress=false)
    end
    # Resume with ordinary batch moves and check the restored source terms.
    iterate!(rng, fit, 2, 0.1; event_batches=1, progress=false)
    for draw in chain.draws
      ref = replay(fit, draw)
      @test isfinite(sum(ref)) && isapprox(draw.score, ref; atol=1e-9)
    end
    wrong = family === ILM ? LinkedShift() : WithSources(LinkedShift())
    for move in (ResamplePath(), wrong, SIRTimeGibbs(), RateGibbs(:beta), RateScale(:beta))
      @test_throws ArgumentError iterate!(rng, fit, 1, 0.1; extra_moves=(move,), progress=false)
    end
    if family === TNILM
      accepted, terms = chain.current, chain.network_logprobabilities
      @test_throws ErrorException iterate!(rng, fit, 1, 0.1; extra_moves=(InterruptReportMove(),),
                                           progress=false)
      @test chain.current === accepted
      @test chain.network_logprobabilities === terms
      iterate!(rng, fit, 1, 0.1; condition_on_network=true, progress=false)
      @test chain.current.score ≈ replay(fit, chain.current)
    end
  end
end

@testset "The envelope follows the reports even when the chain has one event" begin
  pop = Population(DataFrame(id=[1]))
  unit(p, pop, i) = 1.0
  zero_pair(p, pop, i, j) = 0.0
  rf = RiskFunctions{SI}((p, pop, i) -> p[1], unit, zero_pair, unit)
  empty = UnivariateDistribution[]
  priors = RiskPriors{SI}(UnivariateDistribution[Uniform(0.75, 1.25)], empty, empty, empty)
  fit = MCMC(EventObservations{SI}(ILM, [2.0]), EventExtents{SI}(1.0), pop, rf, priors)
  rng = StableRNG(96)
  start!(rng, fit; attempts=1)
  iterate!(rng, fit, 6, 0.1; extra_moves=(EventTimeGibbs(),), event_batches=0, progress=false)
  chain = first(fit.markov_chains)
  dates = [first(events.infection) for events in chain.events]
  @test all(t -> 1 <= t <= 2, dates) && length(unique(dates)) == 7
  @test all(draw -> iszero(draw.score.epidemic), chain.draws)
end


@testset "A declared graph and a preset use the same moves and target" begin
  custom = DiseaseGraph([:R, :I, :S], [Transition(:removal, :I, :R),
                        Transition(:infection, :S, :I; acquisition=true)]; infectious=[:I])
  pop, initial = Population(DataFrame(id=1:3)), [:I, :S, :S]
  rates = (infection=SourceRates(0.2, [0.0 1 2; 0 0 3; 1 2 0]), removal=0.25)
  sequence = GeneticData(JC69(0.25), [SequenceSample(4, 2, 2.5, RNASeq("GA")),
                         SequenceSample(2, 3, 2.5, RNASeq("GU"))])
  events = [Event(11, 2, :infection, 1.0), Event(12, 3, :infection, 2.0),
            Event(5, 1, :removal, 3.0)]
  for family in (ILM, TNILM, PhyloILM)
    genetics = family === PhyloILM ? sequence : nothing
    links = family === ILM ? nothing : [Transmission(EpisodeID(2, 11), EpisodeID(1, 0)),
                                       Transmission(EpisodeID(3, 12), EpisodeID(2, 11))]
    function paired(g)
      model = EpidemicModel(family, g, pop, initial, (0, 4), rates; genetics=genetics)
      h = History(g, initial, model.window, events)
      reference = replay(model, h; sources=links)
      @test isfinite(sum(reference))
      @test reference ≈ replay(model, h; sources=links, incremental=true)
      probs = family === PhyloILM ? source_probabilities(model, h; sources=links) :
                                   source_probabilities(model, h)
      fit = MCMC(model)
      start!(StableRNG(8), fit; history=h, sources=links)
      linked = family === ILM ? WithSources(LinkedShift(0.2)) : LinkedShift(0.2)
      iterate!(fit, 3; moves=(EventTimeGibbs(), linked))
      draws = first(fit.markov_chains).draws
      @test all(d -> d.score ≈ replay(fit, d), draws)
      return reference, probs
    end
    score, probs = paired(DiseaseGraph(SIR))
    reordered, weights = paired(custom)
    @test score ≈ reordered
    @test probs == weights
  end
end
