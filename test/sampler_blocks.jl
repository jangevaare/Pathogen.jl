@testset "A sampler swap retains the joint target" for phylo in (false, true)
  start = resume_fixture(phylo)
  for coupled in (false, true)
    network = phylo ? ParentMove(coupled) : ConditionalNetworkDraw(coupled)
    events = BatchedEventMoves(0.07; batch_size=2, shift=!phylo)
    sampler = EpidemicSampler(risk_parameters=TransformedMH(), event_times=events,
                              transmission_network=network)
    m = deepcopy(start)
    initial = deepcopy(rng_snapshot(m.markov_chains[1]))
    a, b = StableRNG(296), StableRNG(296)
    opts = (adapt_cov=4, adapt_until=8, progress=false)
    iterate!(a, m, 14, sampler; opts...)
    mc = m.markov_chains[1]
    @test mc.iterations == length(mc.statistics) == 14
    @test isequal(convert(Matrix{Float64}, mc.events[1]), initial[2][1])
    @test mc.transmission_network[1].internal == initial[4][1][2]
    @test all(i -> isapprox(mc.log_posterior[i], reference_joint_score(mc, m, i);
                            atol=1e-8, rtol=1e-10), eachindex(mc.events))
    partial = deepcopy(start)
    iterate!(b, partial, 5, sampler; opts...)
    iterate!(b, partial, 9, sampler; opts...)
    @test isequal(rng_snapshot(mc), rng_snapshot(partial.markov_chains[1]))
    @test rand(a) == rand(b)

    stats = sampler_statistics(m; burnin=3)
    movement = diagnostic_movement(m; burnin=3)
    i = findfirst(==(:events), stats.block)
    j = findfirst(==(:network), stats.block)
    @test stats.sweeps[i] == 11
    @test stats.max_batch_size[i] == 2
    @test stats.accepted[i] + stats.support_failures[i] <= stats.proposals[i]
    @test stats.mean_event_change_fraction[i] ≈ movement.mean_event_change_fraction[1]
    @test stats.no_event_change_fraction[i] ≈ movement.no_event_change_fraction[1]
    @test stats.changed_parents[j] ≈ 11 * movement.mean_changed_parents[1]
    @test all(x -> x >= 0, stats.seconds)
    if phylo
      @test stats.sequence_calls[1] == 0
      @test stats.likelihood_calls[2] == 0
      @test stats.proposals[2] == 11
      @test stats.proposals[j] == (coupled ? 0 : 11)
    else
      @test stats.draws[j] == 11
      @test stats.proposals[j] == 0
      @test stats.draws[i] == 11
    end

    # A change of coordinates starts fresh moments for the changed block.
    iterate!(a, m, 1, EpidemicSampler(event_times=events, transmission_network=network);
             adapt_cov=4, adapt_until=20, progress=false)
    @test Pathogen.OnlineStats.nobs(mc.Σrp) == 1
    empty!(mc.statistics)
    @test all(ismissing, sampler_statistics(m).proposals)
  end
end

@testset "Repeated PhyloILM parent steps condition on the most recent tree" begin
  @test_throws ArgumentError ParentMove(proposals=0)
  @test_throws ArgumentError ParentMove(coupled=true, proposals=2)
  m = resume_fixture(true)
  mc = m.markov_chains[1]
  a, b = StableRNG(64), StableRNG(64)
  w1, w2 = Pathogen._sweep_work(m), Pathogen._sweep_work(m)
  c1, c2 = Pathogen._BlockStats(), Pathogen._BlockStats()
  s1, s2 = Pathogen._current(mc, w1, c1), Pathogen._current(mc, w2, c2)
  for _ in 1:20
    Pathogen._network!(a, s1, w1, ParentMove(proposals=5), c1)
    for _ in 1:5
      Pathogen._network!(b, s2, w2, ParentMove(), c2)
    end
    @test s1.sequence == s2.sequence
    @test s1.network.internal == s2.network.internal
    @test s1.terms == s2.terms
  end
  @test rand(a) == rand(b)
  @test c1.likelihood_calls == c2.likelihood_calls == 1
  @test c1.sequence_calls == c2.sequence_calls
  @test c1.changes == c2.changes
  @test c1.accepted == c2.accepted
  @test c1.proposals == c2.proposals == 100
  sampler = EpidemicSampler(event_times=SIRTimeGibbs(infection_window=0.05),
                             transmission_network=ParentMove(proposals=5))
  iterate!(a, m, 12, sampler; progress=false)
  @test all(i -> isapprox(mc.log_posterior[i], reference_joint_score(mc,m,i);
                          atol=1e-8), eachindex(mc.events))
  stats = sampler_statistics(m)
  network = findfirst(==(:network), stats.block)
  @test stats.proposals[network] == 60
  @test stats.changed_parents[network] <= stats.changes[network] <= stats.accepted[network]
end

@testset "Legacy and configured sampling take the same sweep" for phylo in (false, true)
  a = resume_fixture(phylo)
  b = deepcopy(a)
  legacy = phylo ? (DA_couple=true,) : (condition_on_network=true,)
  sampler = EpidemicSampler(event_times=BatchedEventMoves(0.08; batches=3),
    transmission_network=phylo ? ParentMove(true) : ConditionalNetworkDraw(true),
    joint_parameters=phylo)
  iterate!(StableRNG(902), a, 8, 0.08; event_batches=3, adapt_cov=4, progress=false, legacy...)
  iterate!(StableRNG(902), b, 8, sampler; adapt_cov=4, progress=false)
  @test isequal(rng_snapshot(a.markov_chains[1]), rng_snapshot(b.markov_chains[1]))
  @test isequal(resume_covariances(a.markov_chains[1]), resume_covariances(b.markov_chains[1]))
  bad = phylo ? ConditionalNetworkDraw() : ParentMove()
  @test_throws ArgumentError iterate!(StableRNG(1), a, 1, EpidemicSampler(transmission_network=bad);
                                      progress=false)
  if phylo
    @test_throws ArgumentError iterate!(StableRNG(1), a, 1, 0.1; shift=true, progress=false)
    @test sampler_statistics(a).block[1] == :joint_parameters
  end
end

@testset "Only compatible settings resume the previous tuner" begin
  m = resume_fixture(false)
  mc = m.markov_chains[1]
  a = Pathogen._initial_Σrp(m)
  update(scale) = EpidemicSampler(risk_parameters=AdaptiveMH(scale))
  iterate!(StableRNG(47), m, 5, update(a); adapt_cov=4, progress=false)
  Pathogen._prepare_updates!(mc, update(copy(a)))
  @test Pathogen.OnlineStats.nobs(mc.Σrp) == 5
  mc.risk_state = :previous
  Pathogen._prepare_updates!(mc, update(2a))
  @test Pathogen.OnlineStats.nobs(mc.Σrp) == 0
  @test mc.adapted_Σrp === nothing && mc.risk_state === nothing
end
