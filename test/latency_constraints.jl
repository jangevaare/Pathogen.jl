@testset "Move exposure and onset together at zero latency" begin
  obs = EventObservations{SEI}([2.0])
  extents = EventExtents{SEI}(0.0, 1.0)
  current = Events{SEI}([1.5], [1.5])
  σ = 0.3
  rng = StableRNG(391)

  for indices in ([1], [2], [1, 2], [2, 1])
    proposed, forward = Pathogen._propose_events(copy(rng), current, indices, σ, extents, obs)
    @test proposed.exposure == proposed.infection
    @test proposed.infection != current.infection
    date = first(proposed.infection)
    @test forward ≈ logpdf(truncated(Normal(1.5, σ), 1.0, 2.0), date)
    reverse = Pathogen._event_logproposal(current, proposed, indices, σ, extents, obs)
    @test reverse ≈ logpdf(truncated(Normal(date, σ), 1.0, 2.0), 1.5)
    broken = Events{SEI}([1.5], [1.6])
    @test Pathogen._event_logproposal(broken, current, indices, σ, extents, obs) == -Inf
    @test Pathogen._event_logproposal(broken, current, indices, 0.0, extents, obs) == -Inf
  end
  @test current.exposure == current.infection == [1.5]
  @test Pathogen._date_order(copy(rng),current,extents) == [1]
  mixed = Events{SEI}([-Inf,0.6,NaN],[0.9,0.6,NaN])
  @test sort(Pathogen._date_order(copy(rng),mixed,extents)) == [2,4]
  @test sort(Pathogen._date_order(copy(rng),mixed,EventExtents{SEI}(1.,1.))) == [2,4,5]

  # A known onset fixes both times. Someone exposed at entry has no
  # finite exposure date and can move onset alone.
  pinned = EventExtents{SEI}(0.0, 0.0)
  pinned_obs = EventObservations{SEI}([1.5])
  h, logq = Pathogen._propose_events(copy(rng), current, [1, 2], σ, pinned, pinned_obs)
  @test h.exposure == h.infection == [1.5]
  @test logq == Pathogen._event_logproposal(current, h, [1, 2], σ, pinned, pinned_obs) == 0.0
  initial = Events{SEI}([-Inf], [1.5])
  h, logq = Pathogen._propose_events(copy(rng), initial, [2], σ, extents, obs)
  @test h.exposure == [-Inf] && h.infection != initial.infection
  @test logq ≈ Pathogen._event_logproposal(h, initial, [2], σ, extents, obs)
end

@testset "Linked zero-latency reverse proposals use the proposed network" begin
  extents = EventExtents{SEIR}(0.0, 2.5, 0.0)
  obs = EventObservations{SEIR}([1.0, 1.25, 2.8, 3.2], [1.5, 2.4, 3.5, 4.0])
  function dates(t)
    onset = [0.25, 0.75, t, 2.5]
    return Events{SEIR}(copy(onset), onset, copy(obs.removal))
  end
  function network(parent)
    net = TransmissionNetwork(4)
    net.external[1:2] .= true
    Pathogen.update!(net, parent === nothing ? ExogenousTransmission(3) : EndogenousTransmission(3, parent))
    Pathogen.update!(net, EndogenousTransmission(4, 3))
    return net
  end
  current, proposed = dates(0.5), dates(1.25)
  old_network, new_network = network(1), network(2)
  indices = [3, 7]
  σ = 0.3
  proposal_log(target, start, net) = Pathogen._event_logproposal(target, start, indices, σ, extents, obs, net)
  @test isfinite(proposal_log(proposed, current, old_network))
  @test isfinite(proposal_log(current, proposed, old_network))
  @test proposal_log(current, proposed, new_network) == -Inf
  @test proposal_log(proposed, current, new_network) == -Inf
  @test proposal_log(dates(0.75), proposed, new_network) == -Inf  # Source onset after exposure on a tie.
  @test isfinite(proposal_log(dates(2.4), proposed, new_network))  # Source removal after exposure on a tie.
  # The same strict child bound applies when fixed parents are indexed.
  external = network(nothing)
  tied = dates(2.5)
  @test proposal_log(tied, proposed, external) == -Inf
  @test Pathogen._event_logproposal(tied, proposed, indices, σ, extents, obs,
                                    external, Pathogen._children(external)) == -Inf
end

@testset "One-pass inference moves exact zero-latency dates" begin
  pop = Population(DataFrame(id=[1]))
  unit_rate(p, population, i) = 1.0
  zero_pair(p, population, i, j) = 0.0
  rf = RiskFunctions{SEI}((p, population, i) -> p[1], unit_rate, zero_pair, unit_rate, unit_rate)
  empty = UnivariateDistribution[]
  priors = RiskPriors{SEI}(UnivariateDistribution[Uniform(0.75, 1.25)], empty, empty, empty, empty)
  extents = EventExtents{SEI}(0.0, 1.0)
  for family in (ILM, TNILM, PhyloILM)
    if family === PhyloILM
      obs = EventObservations{SEI}([2.0], [RNASeq("AC")])
      fit = MCMC(obs, extents, pop, rf, priors, JC69abs, UnivariateDistribution[Beta(2, 8)])
      options = (DA_couple=true,)
    else
      obs = EventObservations{SEI}(family, [2.0])
      fit = MCMC(obs, extents, pop, rf, priors)
      options = (condition_on_network=family === TNILM,)
    end
    rng = StableRNG(117)
    start!(rng, fit; attempts=1)
    iterate!(rng, fit, 12, 0.2; event_batches=2, adapt_cov=0, progress=false, options...)
    chain = first(fit.markov_chains)
    steps = move_diagnostics(fit)
    changes = steps.attempts[startswith.(steps.move,"Dates")]
    @test changes == [12]
    @test first(chain.events).infection != last(chain.events).infection
    @test all(e -> e.exposure == e.infection && 1.0 <= e.infection[1] <= 2.0, chain.events)
    @test all(k -> sum(replay(fit, chain, k)) ≈ chain.log_posterior[k], eachindex(chain.events))
  end
end

@testset "Rounding an exposure does not unpin the observed onset" begin
  observation = EventObservations{SEI}(ILM,[0.1])
  extents = EventExtents{SEI}((9.,10.),0.)
  exposure = 0.1 - 10.
  @test exposure + 10. < 0.1
  dates = Events{SEI}([exposure],[0.1])
  @test Pathogen._infection_report_bounds(1,extents,observation,dates) == (0.1,0.1)
  @test Pathogen._report_score([:S],extents,observation,dates) == 0.
  @test Pathogen._report_score([:S],extents,observation,
                                Events{SEI}([prevfloat(exposure)],[0.1])) == -Inf
  proposed, logq = Pathogen._propose_events(StableRNG(3),dates,[2],0.2,extents,observation)
  @test proposed.infection == [0.1]
  @test logq == Pathogen._event_logproposal(dates,proposed,[2],0.2,extents,observation) == 0.
end
