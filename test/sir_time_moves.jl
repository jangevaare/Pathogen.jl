function hand_sir_rates(e; sparks=0.0)
  n = length(e.infection)
  w = [0.0 2.0 3.0; 0.0 0.0 5.0; 0.0 7.0 0.0]
  pop = Population(DataFrame(rate=ones(n)), w)
  rf = RiskFunctions{SIR}((p,pop,i) -> p[1], (p,pop,i) -> 1.0,
    (p,pop,i,k) -> pop.distances[k,i], (p,pop,i) -> 1.0, (p,pop,i) -> pop.risks[i,:rate])
  rp = RiskParameters{SIR}([sparks], Float64[], Float64[], Float64[], Float64[])
  return Pathogen._sir_rates(rf, rp, pop, e)
end

function hand_line(e, bounds, obs, network, direction; sparks=0.0)
  rates = hand_sir_rates(e; sparks=sparks)
  return Pathogen._sir_line!(Pathogen._SIRLine(3), rates, e, bounds, obs,
                             network, Pathogen._children(network), direction)
end

@testset "A conditional time can cross an unrelated infection and become first" begin
  net = TransmissionNetwork([true, false, false], Bool[0 1 1; 0 0 0; 0 0 0])
  e = Events{SIR}([-Inf, 1.0, 2.0], [5.0, 8.0, 6.0])
  obs = EventObservations{SIR}([-Inf, 4.0, 3.0], [6.0, 9.0, 7.0])
  line = hand_line(e, EventExtents{SIR}(4.0, 2.0), obs, net, [2])
  @test (line.lower, line.upper) == (-1.0, 3.0)
  @test length(line.segments) == 2
  a, b = line.segments
  @test a.right == b.left == 1.0
  @test a.slope == 10.0 && b.slope == -8.0
  left = -expm1(-20.0)/10
  right = -expm1(-16.0)/8
  @test exp(Pathogen._log_difference(a.logmass, b.logmass)) ≈ left/right
  rng = StableRNG(408)
  samples = [1.0 + Pathogen._sir_displacement(rng, line) for i in 1:10_000]
  @test 0 < minimum(samples) < maximum(samples) < 4
  @test abs(count(x -> x < 2, samples)/length(samples) - left/(left+right)) < 0.025
  @test abs(count(x -> x < 1.9, samples)/length(samples) -
            (exp(-1) - exp(-20))/(10*(left+right))) < 0.02
end

@testset "Moving a group leaves internal gaps fixed but respects removal dates" begin
  e = Events{SIR}([-Inf, 1.0, 2.0], [4.0, 3.0, 6.0])
  obs = EventObservations{SIR}([-Inf, 2.5, 3.5], [5.0, 4.0, 7.0])
  bounds = EventExtents{SIR}(2.0, 2.0)
  net = TransmissionNetwork([true, false, false], Bool[0 1 1; 0 0 0; 0 0 0])
  line = hand_line(e, bounds, obs, net, [2,3])
  @test (line.lower, line.upper) == (-0.5, 1.5)
  a, b = line.segments
  @test a.right == b.left == 1.0
  @test (a.slope, b.slope) == (3.0, 8.0)
  chain = TransmissionNetwork([true, false, false], Bool[0 1 0; 0 0 1; 0 0 0])
  restricted = hand_line(e, bounds, obs, chain, [2,3])
  @test restricted.upper == 1.0
  @test length(restricted.segments) == 1
  groups = Pathogen._infection_groups([2,3], e, chain, Pathogen._children(chain), hand_sir_rates(e), 4.0)
  @test groups == [[2],[3],[2,3]]
  @test Pathogen._displace!(e, restricted, [2,3], 0.25)
  @test e.infection == [-Inf, 1.25, 2.25]
  reverse = hand_line(e, bounds, obs, chain, [2,3])
  @test (reverse.lower, reverse.upper) == (-0.75, 0.75)

  almost = Events{SIR}([1.0, prevfloat(1.0)], [NaN, NaN])
  line = Pathogen._reset_line!(Pathogen._SIRLine(2), -0.5, 0.5)
  @test !Pathogen._displace!(almost, line, [2,1], 0.25)
  @test almost.infection == [1.0, prevfloat(1.0)]

  # At this offset the two dates are still distinct, but 1.5 rounds to
  # a gap of 2. A retained parent can have a high transmission rate.
  gap = Events{SIR}([0.0, 1.5], [NaN, NaN])
  wide = Pathogen._reset_line!(Pathogen._SIRLine(2), -1.0, 2.0e16)
  @test (1.0e16 + 1.5) - 1.0e16 == 2.0
  @test !Pathogen._displace!(gap, wide, [1,2], 1.0e16)
  @test gap.infection == [0.0, 1.5]

  # The same issue can occur at ordinary calendar times if the rate of
  # transmission is high enough for the gap to be one unit in the last place.
  near = Events{SIR}([-Inf, 0.5, nextfloat(0.5)], fill(NaN, 3))
  reports = EventObservations{SIR}([-Inf, 1.55, 1.55], fill(NaN, 3))
  free = hand_line(near, EventExtents{SIR}(1.2, 1.0), reports, chain, [2,3])
  shift = free.lower + 0.14453125 * (free.upper - free.lower)
  @test (nextfloat(0.5) + shift) - (0.5 + shift) == 2eps(0.5)
  @test !Pathogen._displace!(near, free, [2,3], shift)
  @test near.infection == [-Inf, 0.5, nextfloat(0.5)]
end

@testset "A uniform auxiliary window has the same normalizer in reverse" begin
  e = Events{SIR}([-Inf, 1.0, 2.0], [5.0, 8.0, 6.0])
  net = TransmissionNetwork([true,false,false], Bool[0 1 1; 0 0 0; 0 0 0])
  obs = EventObservations{SIR}([-Inf, 4.0, 3.0], [6.0, 9.0, 7.0])
  extents = EventExtents{SIR}(4.0, 2.0)
  rates, children = hand_sir_rates(e), Pathogen._children(net)
  window = (-0.75, 1.25)
  forward = Pathogen._sir_line!(Pathogen._SIRLine(3), rates, e, extents, obs,
                                net, children, [2], window)
  @test (forward.lower, forward.upper) == window
  # Cross the other infection at 2. The slope on the final eighth is -8.
  shift = 1.125
  @test Pathogen._displace!(e, forward, [2], shift)
  reverse = Pathogen._sir_line!(Pathogen._SIRLine(3), rates, e, extents, obs,
                                net, children, [2], window .- shift)
  @test length(forward.segments) == length(reverse.segments) == 2
  for (f, r) in zip(forward.segments, reverse.segments)
    @test f.left - shift == r.left && f.right - shift == r.right
    @test f.slope == r.slope
    @test Pathogen._log_difference(f.logmass, r.logmass) == 0
  end
  height(l, x) = sum(s.slope * clamp(x - s.left, 0.0, s.right - s.left) for s in l.segments)
  @test height(forward, shift) - height(reverse, -shift) == 10 - 8/8
  @test_throws ArgumentError SIRTimeGibbs(infection_window=0.0)
  @test_throws ArgumentError SIRTimeGibbs(infection_window=NaN)
end

@testset "Endpoint hazards and degenerate windows" begin
  obs = EventObservations{SIR}([-Inf, NaN, NaN], [5.0, NaN, NaN])
  bounds = EventExtents{SIR}(2.0, 2.0)
  e = Events{SIR}([-Inf, NaN, NaN], [4.0, NaN, NaN])
  net = TransmissionNetwork([State_I, State_S, State_S])
  line = hand_line(e, bounds, obs, net, 1; sparks=1.0)
  @test line.segments[1].slope == 0.0
  @test Pathogen._sir_displacement(StableRNG(23), line) ≈ 2 * rand(StableRNG(23)) - 1
  e.infection[2] = 2.0
  obs.infection[2] = 2.5
  net.internal[1,2] = true
  # While 1 remains infectious the last segment has rate 1 + 3 + (1 + 1 + 5).
  line = hand_line(e, bounds, obs, net, 1; sparks=1.0)
  @test line.segments[1].slope == -11.0
  obs.removal[1] = 4.0
  fixed = hand_line(e, EventExtents{SIR}(2.0, 0.0), obs, net, 1)
  @test isempty(fixed.segments)
  @test Pathogen._sir_displacement(StableRNG(2), fixed) == 0.0
  @test_throws ArgumentError hand_sir_rates(e; sparks=-1.0)
  @test_throws ArgumentError SIRTimeGibbs(link_rate=-0.1)
  @test_throws ArgumentError SIRTimeGibbs(swap_rate=-0.1)
  @test_throws ArgumentError SIRTimeGibbs(sequence_batches=0)

  # The first segment contributes almost no mass. After a very large
  # change of slope the relative masses of the last two must still be right.
  line = Pathogen._reset_line!(Pathogen._SIRLine(1), -1.0, 2.0)
  Pathogen._before!(line, 0.0, 1e18)
  Pathogen._after!(line, 1.0, -1.0)
  Pathogen._segments!(line)
  _, a, b = line.segments
  @test exp(Pathogen._log_difference(b.logmass, a.logmass)) ≈ -expm1(-1.0)
end

@testset "A missing date cannot silently drop an initial source from the hazard" begin
  states = [State_I, State_S, State_S]
  e = Events{SIR}([NaN, 1.0, 2.0], fill(NaN, 3))
  plan() = Pathogen._event_plan(StableRNG(63), SIRTimeGibbs(), e, states)
  @test_throws ArgumentError plan()
  e.infection[1] = -Inf
  @test plan() == ([2,3], Int[])
  states[1] = State_R
  @test_throws ArgumentError plan()
  e.removal[1] = -Inf
  @test plan() == ([2,3], Int[])
  states[1] = State_S
  @test_throws ArgumentError plan()
end

struct SwapTestRNG <: AbstractRNG
  uniform::Float64
end
Random.rand(rng::SwapTestRNG) = rng.uniform

@testset "High rates can magnify a one-bit change in an infection gap" begin
  a = 0.5
  b = a + 100000001 * eps(a)
  e = Events{SIR}([-Inf, a, b], fill(NaN, 3))
  net = TransmissionNetwork([true,false,false], Bool[0 1 0; 0 0 1; 0 0 0])
  obs = EventObservations{SIR}([-Inf, a+0.125, b+0.125], fill(NaN, 3))
  extents = EventExtents{SIR}(0.25, 1.0)
  pop = Population(DataFrame(x=ones(3)), [0.0 1.0 0.0; 0.0 0.0 1e16; 0.0 0.0 0.0])
  rf = RiskFunctions{SIR}(_zero, perf_one, perf_distance_pair, perf_one, _zero)
  rp = RiskParameters{SIR}((Float64[] for _ in 1:5)...)
  priors = RiskPriors{SIR}((UnivariateDistribution[] for _ in 1:5)...)
  m = MCMC(obs, extents, pop, [State_I, State_S, State_S], rf, priors)
  rng = SwapTestRNG(0.6250000000000002)
  rates = Pathogen._sir_rates(rf, rp, pop, e)
  line = Pathogen._sir_line!(Pathogen._SIRLine(3), rates, e, extents, obs, net,
                             Pathogen._children(net), [2,3])
  shift = Pathogen._sir_displacement(rng, line)
  @test (b + shift) - (a + shift) ≈ b - a
  @test abs((b + shift) - (a + shift) - (b - a)) * 1e16 > 1
  @test !Pathogen._displace!(e, line, [2,3], shift)
  @test e.infection == [-Inf, a, b]
  @test Pathogen._displace!(copy(e), line, [2,3], 0.03125)
  @test Pathogen._shift_events(rng, e, extents, obs, sum(rates.pair)) === e

  # In the general time update the replay supplies the numerical check.
  # A rejected translation must leave the original score and rates intact.
  work, stats = Pathogen._sweep_work(m), Pathogen._SweepStats(1, false)
  ll, tr, ids = Pathogen._replay!(work, rp, e, stats.events)
  terms = Pathogen._parent_terms(m, net, tr, ids)
  s = Pathogen._Current{SIR}(e, net, rp, nothing, ll, 0.0, 0.0, terms)
  move = BatchedEventMoves(batches=0, shift=true)
  Pathogen._events!(rng, s, work, move, ConditionalNetworkDraw(true), Int[], stats)
  @test s.events === e && ll == s.epidemic
  @test stats.events.changes == 0 && stats.events.likelihood_calls == 2
  @test !work.rates_current
  Pathogen._network!(StableRNG(84), s, work, ConditionalNetworkDraw(true), stats.network)
  @test work.rates_current && s.terms == terms && stats.network.likelihood_calls == 1
end

@testset "SIR time and source draws on two triangles with known mass" begin
  # With zero removal rates, ordering 2 before 3 has density
  # 2 exp(-6(t3-t2)), and the other ordering has exp(-1.5(t2-t3)).
  # The first jump is conditioned on its occurrence in both regions.
  integral(k) = (k - 1 + exp(-k)) / k^2
  p = 2 * integral(6) / (2 * integral(6) + integral(1.5))
  pop = Population(DataFrame(x=ones(3)), [0.0 1.0 2.0; 0.0 0.0 4.0; 0.0 0.5 0.0])
  obs = EventObservations{SIR}([-Inf, 1.0, 1.0], fill(NaN, 3))
  rf = RiskFunctions{SIR}(_zero, perf_one, perf_distance_pair, perf_one, _zero)
  priors = RiskPriors{SIR}((UnivariateDistribution[] for _ in 1:5)...)
  for (threshold, swap) in ((Inf, Inf), (0.0, Inf), (0.0, 0.5))
    m = MCMC(obs, EventExtents{SIR}(1.0, 1.0), pop, [State_I, State_S, State_S], rf, priors)
    rng = StableRNG(452)
    start!(rng, m; attempts=5, progress=false)
    sampler = EpidemicSampler(event_times=SIRTimeGibbs(link_rate=threshold, swap_rate=swap))
    iterate!(rng, m, 6000, sampler; adapt_cov=0, progress=false)
    mc = m.markov_chains[1]
    times, networks = mc.events[1002:end], mc.transmission_network[1002:end]
    @test abs(count(e -> e.infection[2] < e.infection[3], times)/5000 - p) < 0.06
    @test abs(count(n -> n.internal[2,3], networks)/5000 - p*4/6) < 0.06
    @test abs(count(n -> n.internal[3,2], networks)/5000 - (1-p)/3) < 0.06
    if isfinite(swap)
      @test all(s -> s.events.proposals == s.events.info.swap_candidates == 1, mc.statistics)
      @test all(i -> isapprox(mc.log_posterior[i], reference_joint_score(mc,m,i);
                             atol=1e-8), 1:131:length(mc.events))
    end
  end

  # At gap 0.1, reversing the order has marginal density ratio exp(0.45)/2.
  # The old parent 2 is impossible for 3 after an accepted exchange.
  m = MCMC(obs, EventExtents{SIR}(1.0, 1.0), pop, [State_I, State_S, State_S], rf, priors)
  e = Events{SIR}([-Inf, 0.4, 0.5], fill(NaN, 3))
  net = TransmissionNetwork([true,false,false], Bool[0 1 0; 0 0 1; 0 0 0])
  rp = RiskParameters{SIR}((Float64[] for _ in 1:5)...)
  rates = Pathogen._sir_rates(rf, rp, pop, e)
  @test Pathogen._swap_pairs(m, [2,3], rates, 0.5) == [(2,3)]
  @test isempty(Pathogen._swap_pairs(m, [2,3], rates, 0.6))
  for accept in (false, true)
    w, stats = Pathogen._sweep_work(m), Pathogen._BlockStats()
    ll, tr, ids = Pathogen._replay!(w, rp, e, stats)
    s = Pathogen._Current{SIR}(e, net, rp, nothing, ll, 0.0, 0.0,
                               Pathogen._parent_terms(m, net, tr, ids))
    w.rates_current = true
    u = exp(0.45)/2 + (accept ? -1e-5 : 1e-5)
    @test Pathogen._swap_infections!(SwapTestRNG(u), s, w, 2, 3, stats) == accept
    @test w.rates_current == accept
    @test s.events.infection == (accept ? [-Inf,0.5,0.4] : [-Inf,0.4,0.5])
    @test e.infection == [-Inf,0.4,0.5]
    Pathogen._network!(StableRNG(42), s, w, ConditionalNetworkDraw(true), stats)
    @test w.rates_current && stats.likelihood_calls == (accept ? 2 : 3)
    score, fresh, tx = Pathogen.loglikelihood(rp, rf, s.events, pop, m.starting_states)
    @test s.epidemic ≈ score
    @test isfinite(sum(s.terms))
    @test Pathogen._parent_terms(m,s.network,fresh,tx) ≈ s.terms
    if !accept
      obs.infection[2] = 0.45
      @test !Pathogen._swap_infections!(SwapTestRNG(0.0), s, w, 2, 3, stats)
      @test stats.support_failures == 1 && w.rates_current
      obs.infection[2] = 1.0
    end
  end
end

@testset "Fresh joint scores after SIR conditional draws" for phylo in (false, true)
  m = resume_fixture(phylo)
  resumed = deepcopy(m)
  mc = m.markov_chains[1]
  initial = deepcopy(mc.events[1])
  move = SIRTimeGibbs(link_rate=0.0, sequence_batches=2, shift=!phylo)
  sampler = EpidemicSampler(event_times=move)
  opts = (adapt_cov=4, adapt_until=9, progress=false)
  rng, other = StableRNG(218), StableRNG(218)
  iterate!(rng, m, 24, sampler; opts...)
  iterate!(other, resumed, 6, sampler; opts...)
  iterate!(other, resumed, 18, sampler; opts...)
  @test isequal(rng_snapshot(mc), rng_snapshot(resumed.markov_chains[1]))
  @test rand(rng) == rand(other)
  @test isequal(convert(Matrix{Float64}, initial), convert(Matrix{Float64}, mc.events[1]))
  for i in eachindex(mc.events)
    @test mc.log_posterior[i] ≈ reference_joint_score(mc, m, i) atol=1e-8
  end
  @test all(s -> s.events.likelihood_calls == 1, mc.statistics)
  @test all(s -> s.events.draws >= s.finite_times, mc.statistics)
  @test all(s -> s.events.accepted <= s.events.proposals, mc.statistics)
  if phylo
    @test all(s -> s.events.sequence_calls == s.events.proposals, mc.statistics)
    @test_throws ArgumentError Pathogen._resolve_sampler(m,
        EpidemicSampler(event_times=SIRTimeGibbs(shift=true)))
    @test_throws ArgumentError Pathogen._resolve_sampler(m,
        EpidemicSampler(event_times=SIRTimeGibbs(swap_rate=1.0)))
  else
    @test all(s -> s.events.proposals == 0 && s.events.sequence_calls == 0, mc.statistics)
  end
  # With no groups or common shift, each infection moves at most one window.
  local_move = SIRTimeGibbs(infection_window=0.04, sequence_batches=2)
  iterate!(rng, m, 12, EpidemicSampler(event_times=local_move); opts...)
  for i in 26:37
    old, new = mc.events[i-1].infection, mc.events[i].infection
    @test all(j -> !isfinite(old[j]) || abs(new[j] - old[j]) <= 0.04, eachindex(old))
    @test mc.log_posterior[i] ≈ reference_joint_score(mc, m, i) atol=1e-8
  end
  bad = phylo ? ParentMove(true) : ConditionalNetworkDraw(false)
  @test_throws ArgumentError Pathogen._resolve_sampler(m,
      EpidemicSampler(event_times=move, transmission_network=bad))
  n = length(m.starting_states)
  m.transmission_network_prior = TNDistribution(ones(n), ones(n,n))
  @test_throws ArgumentError Pathogen._resolve_sampler(m, sampler)
end
