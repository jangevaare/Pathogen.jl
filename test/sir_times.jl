@testset "SIR time conditionals at the ends of follow-up" begin
  pop = Population(DataFrame(x=ones(3)), [0.0 2.0 3.0; 0.0 0.0 5.0; 0.0 7.0 0.0])
  rf = RiskFunctions{SIR}(_zero, _one, perf_distance_pair, _one, _one)
  rp = RiskParameters{SIR}((Float64[] for _ in 1:5)...)
  e = Events{SIR}([-Inf, 1.0, 2.0], [5.0, NaN, 6.0])
  obs = EventObservations{SIR}([-Inf, 4.0, 4.0], [9.0, NaN, 9.0])
  extents = EventExtents{SIR}(4.0, 5.0)
  net = TransmissionNetwork([State_I, State_S, State_S])
  net.internal[1, 2] = net.internal[1, 3] = true
  rates = Pathogen._sir_rates(rf, rp, pop, e)
  line = Pathogen._SIRLine(3)
  function slopes(step)
    Pathogen._sir_line!(line, rates, e, extents, obs, net, Pathogen._children(net), step)
    return [s.slope for s in line.segments]
  end
  # Before infection 3, delaying infection 2 shortens follow-up at the
  # initial hazard 6. After it, both 1 and 3 can infect 2.
  @test slopes([2]) == [1 - 2 + 5 + 6, 1 - 2 - 7]
  @test (line.lower, line.upper) == (0.0, 4.0)
  # After the last removal, case 2 is still infectious.
  @test slopes(3) == [-1.0, -2.0]
  net.internal[1, 3] = false
  net.internal[2, 3] = true
  groups = Pathogen._infection_groups([2, 3], e, net, Pathogen._children(net), rates, 5.0)
  @test groups == [[2], [3], [2, 3]]
  @test slopes([2, 3]) == [3.0]
end

@testset "A small positive infection hazard stays in support" begin
  q = nextfloat(0.0)
  pop = Population(DataFrame(rate=[4.0, 0.0]), zeros(2, 2))
  rf = RiskFunctions{SIR}(perf_constant, _one, perf_distance_pair, _one, perf_covariate_rate)
  rp = RiskParameters{SIR}([q], (Float64[] for _ in 1:4)...)
  e = Events{SIR}([-Inf, 0.25], [0.5, NaN])
  # The first jump has log probability log(q) - log(4), even when q/4 rounds to zero.
  ll = Pathogen.loglikelihood(rp, rf, e, pop, [State_I, State_S])[1]
  @test ll ≈ log(q) - 1.0
end

@testset "Conditional SIR sweeps" begin
  m = resume_fixture(false)
  mc = m.markov_chains[1]
  initial = copy(mc.events[1])
  move = SIRTimeGibbs(link_rate=1.0, reversals=4)
  @test_throws ArgumentError iterate!(m, 1, move; condition_on_network=false)
  @test_throws ArgumentError iterate!(m, 1, move; event_batches=3)
  rng = StableRNG(948)
  iterate!(rng, m, 6, move; progress=false, adapt_until=4)
  @test isequal(mc.events[1].infection, initial.infection)
  @test isequal(mc.events[1].removal, initial.removal)
  @test !isequal(mc.events[end].infection, initial.infection)
  @test mc.log_posterior ≈ [reference_joint_score(mc, m, i) for i in eachindex(mc.events)]
  changed = MCMC(m; tnprior=TNDistribution(mc.transmission_network))
  @test isempty(changed.markov_chains)
  @test_throws ArgumentError iterate!(rng, mc, changed, 1, move)
end

@testset "Reversing a transmission hands over only the earlier children" begin
  states = [State_I; fill(State_S, 4)]
  e = Events{SIR}([-Inf, 1.0, 3.0, 2.0, 4.0], [2.5, 6.0, 9.0, 8.0, NaN])
  parents = [0, 1, 2, 2, 2]
  obs = EventObservations{SIR}([-Inf, 4.0, 4.0, 4.0, 5.0], e.removal .+ 1)
  extents = EventExtents{SIR}(4.0, 2.0)
  pop = Population(DataFrame(x=ones(5)), reshape(collect(1.0:25.0), 5, 5))
  rf = RiskFunctions{SIR}(_one, _one, perf_distance_pair, _one, _one)
  rp = RiskParameters{SIR}((Float64[] for _ in 1:5)...)
  rates = Pathogen._sir_rates(rf, rp, pop, e)
  ratio(i) = Pathogen._sir_reversal_logratio(e, parents, obs, extents, rates, i)
  function joint()
    ll, tr, ids = Pathogen.loglikelihood(rp, rf, e, pop, states)
    return ll + sum(log(tr.internal[parents[i], i] / sum(tr, i)) for i in ids)
  end
  before, delta = joint(), ratio(3)
  Pathogen._reverse_transmission!(e, parents, 3)
  @test parents == [0, 3, 1, 3, 2]
  @test delta ≈ joint() - before
  @test ratio(2) ≈ -delta
  Pathogen._reverse_transmission!(e, parents, 2)
  @test parents == [0, 1, 2, 2, 2] && joint() == before
  rates.pair[3, 2] = floatmax(Float64)
  @test ratio(3) == -Inf
  rates.pair[3, 2] = pop.distances[3, 2]
  rates.pair[3, 4] = 0.0
  @test ratio(3) == -Inf
end

@testset "Select the SIR schedule from the graph and rate assumptions" begin
  g = DiseaseGraph([:immune, :naive, :shedding], [
    Transition(:clear, :shedding, :immune),
    Transition(:acquire, :naive, :shedding; acquisition=true)]; infectious=[:shedding])
  initial = [:shedding, :naive, :naive, :naive]
  pop = Population(DataFrame(id=1:4))
  pair = LocalRate((p, pop, i, j, states, period) ->
    states[j] === :shedding && states[i] === :naive ? 1.0 : 0.0)
  rates = (acquire=SourceRates(0.1, pair; candidates=[[2], [1,3], [1,2], [2]]),
           clear=LocalRate((p, pop, i, s, k) -> s[i] === :shedding ? 0.4 : 0.0))
  h = History(g, initial, (0, 5), [Event(7, 2, :acquire, 1.0), Event(8, 3, :acquire, 2.0),
                                 Event(13, 1, :clear, 3.0), Event(19, 2, :clear, 4.0)])
  schedule = SIRTimeGibbs(link_rate=0.5, reversals=4)
  for family in (TNILM, ILM), mode in (:fixed, :legacy)
    m = EpidemicModel(family, g, pop, initial, h.window, rates; conditioning=mode)
    fit = MCMC(m; hidden=[2,3], constraints=[EventWindow(2, :clear, 4.0),
                                             EventWindow(2, :acquire, 0.25, 2.75)])
    start!(StableRNG(185), fit; history=h)
    step = family === ILM ? WithSources(schedule) : schedule
    iterate!(StableRNG(41), fit, 5; moves=(step,))
    draws = first(fit.markov_chains).draws
    @test any(d -> d.history.events != h.events, draws)
    for d in draws
      @test d.score ≈ replay(fit, d)
      @test (d.sources === nothing) == (family === ILM)
      by_id = Dict(e.id => e.time for e in d.history)
      @test by_id[13] == 3.0 && by_id[19] == 4.0 && 0.25 <= by_id[7] <= 2.75
    end
  end

  # For the sole acquisition, fixed follow-up contributes a slope given
  # by removal minus acquisition. First-jump conditioning makes it uniform.
  pop1 = Population(DataFrame(id=[1]))
  lone = History(g, [:naive], (0, 2), [Event(1, 1, :acquire, 1)])
  simple = (acquire=SourceRates(0.5, zeros(1, 1)), clear=0.7)
  net = TransmissionNetwork(lone, [Transmission(EpisodeID(1, 1), nothing)])
  for mode in (:fixed, :legacy)
    m = EpidemicModel(TNILM, g, pop1, lone.initial, lone.window, simple; conditioning=mode)
    edges = Pathogen._sir_edges(g)
    dates, limits = Pathogen._sir_dates(MCMC(m).problem, lone, first(edges))
    table = Pathogen._sir_rates(m, dates, NamedTuple(), edges...)
    line = Pathogen._SIRLine(1)
    Pathogen._sir_line!(line, table, dates, limits, nothing, net, Pathogen._children(net), [1])
    @test length(line.segments) == 1
    @test first(line.segments).slope ≈ (mode === :fixed ? 0.2 : 0.0)
  end
  @test_throws ArgumentError Pathogen._sir_edges(DiseaseGraph(:SIS))
  @test_throws ArgumentError Pathogen._sir_edges(DiseaseGraph(SEIR))
  varying = EpidemicModel(TNILM, g, pop1, lone.initial, lone.window, simple; changes=[0.25])
  fit = MCMC(varying)
  start!(StableRNG(320), fit; history=lone)
  @test_throws ArgumentError iterate!(fit, 1; moves=(schedule,))
end

@testset "Extreme SIR time conditionals preserve finite support" begin
  rng = StableRNG(562)
  # The integral across the entire interval overflows, yet almost all
  # mass is near the upper endpoint and the draw is representable.
  g = DiseaseGraph([:well,:ill,:immune], [Transition(:onset,:well,:ill; acquisition=true),
                    Transition(:clear,:ill,:immune)]; infectious=[:ill], episode_states=[:well,:ill])
  m = EpidemicModel(TNILM, g, Population(DataFrame(id=[1])), [:well], (-1e300, 0.0),
                    (onset=SourceRates(0.1, zeros(1,1)), clear=1e300))
  fit = MCMC(m)
  h = History(g, m.initial, m.window, [Event(1,1,:onset,-1e-301)])
  start!(rng, fit; history=h)
  iterate!(rng, fit, 1; moves=(SIRTimeGibbs(),))
  d = first(fit.markov_chains).current
  @test -1e-298 < first(d.history).time < 0
  @test first(d.history).time != first(h).time
  @test d.score ≈ replay(fit, d)

  # All representable uniform draws fall within a rounding interval
  # around the fixed event at 1.0. Do not manufacture a simultaneous jump.
  rates = (infection=SourceRates(0.1, [0.0 0.0; 2e20 0.0]), removal=[1e20,0.0])
  m = EpidemicModel(TNILM, SIR, Population(DataFrame(id=[1,2])), [:S,:S], (0,2), rates)
  h = History(m.graph, m.initial, m.window, [Event(1,1,:infection,0.5), Event(2,2,:infection,1.0)])
  fit = MCMC(m; hidden=[1])
  start!(rng, fit; history=h)
  iterate!(rng, fit, 1; moves=(SIRTimeGibbs(),))
  d = first(fit.markov_chains).current
  @test d.history.events == h.events
  @test d.score ≈ replay(fit, d)
end
