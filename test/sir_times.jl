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
  m.transmission_network_prior = TNDistribution(mc.transmission_network)
  @test_throws ArgumentError iterate!(m, 1, move)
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
