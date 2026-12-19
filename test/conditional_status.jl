@testset "Conditional SIS probabilities include later visits and other paths" begin
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:3))
  external(p, pop, i, states, period) = period == 1 ? 0.5 : 0.4
  rates = (acquire=SourceRates(external, [0.0 1.0 2.0; 0.3 0.0 0.1; 0.0 0.0 0.0]),
           recover=0.5)
  m = EpidemicModel(ILM, g, pop, fill(:S, 3), (0, 1.5), rates; changes=[0.7])
  law = VisitSchedule([(1, 0.5), (1, 1.4)]; sensitivity=0.8, specificity=0.9)
  fit = MCMC(m, law, [false, true]; hidden=[1, 2], constraints=[EventWindow(2, :acquire, 0.7)])
  events = [Event(1, 2, :acquire, 0.7), Event(2, 2, :recover, 1.2)]
  start!(StableRNG(7), fit; history=History(g, m.initial, m.window, events))
  d = first(fit.markov_chains).current
  @test Pathogen._conditional_status_support(fit, 1)
  @test !Pathogen._conditional_status_support(fit, 2)
  @test !Pathogen._conditional_status_support(fit, 3)

  # Never acquired, infectious, susceptible after recovery. Common
  # survival factors and the other person's constant recovery cancel.
  G(f, extra) = [-f f 0; 0 -(0.5+extra) 0.5; 0 f -f]
  alpha = [1.0 0.0 0.0] * exp(0.5G(0.5, 3)) * Diagonal([0.9, 0.2, 0.9]) *
          exp(0.2G(0.5, 3)) * Diagonal([0.4, 1.4, 0.4])
  beta = exp(0.5G(0.7, 2)) * exp(0.2G(0.4, 3)) * Diagonal([0.1, 0.8, 0.1]) *
         exp(0.1G(0.4, 3)) * ones(3)
  mass = vec(alpha) .* beta
  mass ./= sum(mass)
  status = conditional_status(fit, d, 1, 0.7)
  @test status.ever ≈ mass[2] + mass[3]
  @test status.infectious ≈ mass[2]
  @test status.states[:I] ≈ mass[2]
  @test status.states[:S] ≈ mass[1] + mass[3]
  @test sum(values(status.states)) ≈ 1
  @test abs(status.infectious - alpha[2] / sum(alpha)) > 0.01

  # The saved focal history contributes no dates or acquisition indicator.
  alternate = History(g, m.initial, m.window, [events; Event(3, 1, :acquire, 0.3)])
  start!(StableRNG(8), fit; history=alternate)
  @test conditional_status(fit, last(fit.markov_chains).current, 1, 0.7) == status
  @test conditional_status(fit, 1, 0.7; burnin=0).states == status.states

  # Changing a different hidden path changes the conditional estimate.
  earlier = retime(alternate, 2, 1.0)
  start!(StableRNG(9), fit; history=earlier)
  changed = conditional_status(fit, last(fit.markov_chains).current, 1, 0.7)
  @test abs(changed.infectious - status.infectious) > 1e-4
  pooled = conditional_status(fit, 1, 0.7; burnin=0)
  @test pooled.ever ≈ (2 * status.ever + changed.ever) / 3
  @test pooled.infectious ≈ (2 * status.infectious + changed.infectious) / 3
  @test conditional_status(fit, d, 1) == conditional_status(fit, d, 1, 1.5)
  @test conditional_status(fit, d, 1, 0.0) == (ever=0.0, infectious=0.0, states=Dict(:S=>1.0, :I=>0.0))
  @test_throws ArgumentError conditional_status(fit, d, 2)
  @test_throws ArgumentError conditional_status(fit, d, 3)
  @test_throws ArgumentError conditional_status(fit, d, 1, -0.1)
  @test_throws ArgumentError conditional_status(fit, d, 1, NaN)
end

@testset "Conditional status includes all roster-dependent hazards" begin
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:3))
  acquire(p, pop, i, states, period) = i == 1 ? 1.0 : i == 3 ? 1e20 : 0.0
  recover(p, pop, i, states, period) = i == 2 ? (states[1] === :I ? 3.0 : 1.0) : 0.0
  m = EpidemicModel(ILM, g, pop, [:S, :I, :S], (0, 1), (acquire=acquire, recover=recover))
  fit = MCMC(m; hidden=[1])
  h = History(g, m.initial, m.window, [Event(1, 2, :recover, 0.5)])
  start!(StableRNG(1), fit; history=h)
  d = first(fit.markov_chains).current
  # Before recovery, the other person's exit rate increases by 2
  # while person 1 is in I. Their jump favors I 3:1.
  A = [1.0 0.0] * exp(0.5 * [-1.0 1.0; 0.0 -2.0]) * Diagonal([1.0, 3.0])
  A *= exp(0.5 * [-1.0 1.0; 0.0 0.0])
  @test conditional_status(fit, d, 1).infectious ≈ A[2] / sum(A)
end

@testset "Latent, entry and recurrent states" begin
  pop = Population(DataFrame(id=[1]))
  g = DiseaseGraph([:naive, :latent, :active], [
    Transition(:acquire_a, :naive, :latent; acquisition=true),
    Transition(:acquire_b, :naive, :latent; acquisition=true),
    Transition(:onset, :latent, :active)]; infectious=[:active])
  m = EpidemicModel(ILM, g, pop, [:naive], (0, 1), (acquire_a=0.3, acquire_b=0.7, onset=1.0))
  fit = MCMC(m)
  start!(StableRNG(1), fit; history=History(g, m.initial, m.window))
  t = 0.6
  status = conditional_status(fit, first(fit.markov_chains).current, 1, t)
  @test status.ever ≈ 1-exp(-t)
  @test status.infectious ≈ 1-(1+t)*exp(-t)
  @test status.states[:latent] ≈ t*exp(-t)

  g = DiseaseGraph(:SIS)
  m = EpidemicModel(ILM, g, pop, [:I], (0, 2), (acquire=1.0, recover=1.0))
  fit = MCMC(m)
  start!(StableRNG(2), fit; history=History(g, m.initial, m.window))
  d = first(fit.markov_chains).current
  status = conditional_status(fit, d, 1, t)
  @test status.ever ≈ 1-(1+t)*exp(-t)
  @test status.infectious ≈ (1+exp(-2t))/2
  @test conditional_status(fit, d, 1, 0.0).infectious == 1.0
  @test conditional_status(fit, d, 1, 0.0).ever == 0.0
end

@testset "Conditional status marginalizes source links" begin
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:2))
  rates = (acquire=SourceRates(0.5, [0.0 1.0; 0.0 0.0]), recover=0.5)
  function makefit(M; kwargs...)
    m = EpidemicModel(M, g, pop, [:S, :S], (0, 1), rates; kwargs...)
    return MCMC(m; hidden=[1])
  end
  ilm = makefit(ILM)
  tn = makefit(TNILM)
  fail = makefit(TNILM; tnprior=TNPrior([1.0, 0.0], ones(2, 2)))
  h = History(g, [:S, :S], (0, 1), [Event(1, 1, :acquire, 0.2), Event(2, 2, :acquire, 0.5)])
  start!(StableRNG(3), ilm; history=h)
  start!(StableRNG(3), tn; history=h, sources=[Transmission(EpisodeID(1, 1), nothing),
                                              Transmission(EpisodeID(2, 2), EpisodeID(1, 1))])
  start!(StableRNG(3), tn; history=h, sources=[Transmission(EpisodeID(1, 1), nothing),
                                              Transmission(EpisodeID(2, 2), nothing)])
  ilm_status = conditional_status(ilm, first(ilm.markov_chains).current, 1)
  @test Pathogen._conditional_status_support(tn, 1)
  @test !Pathogen._conditional_status_support(fail, 1)
  @test_throws ArgumentError conditional_status(fail, first(tn.markov_chains).current, 1)
  @test all(chain -> conditional_status(tn, chain.current, 1) == ilm_status, tn.markov_chains)
end

@testset "Conditional status rescales long intervals and rare evidence" begin
  pop = Population(DataFrame(id=[1]))
  g = DiseaseGraph([:S, :I], [Transition(:acquire, :S, :I; acquisition=true)]; infectious=[:I])
  m = EpidemicModel(ILM, g, pop, [:S], (0, 1), (acquire=1000.0,))
  fit = MCMC(m, VisitSchedule([(1, 1)]), [false])
  start!(StableRNG(3), fit; history=History(g, m.initial, m.window))
  d = first(fit.markov_chains).current
  status = conditional_status(fit, d, 1, 0.5)
  @test status.ever == status.infectious == 0
  @test status.states[:S] == 1

  g = DiseaseGraph([:S, :E, :I], [Transition(:acquire, :S, :E; acquisition=true),
                                  Transition(:onset, :E, :I)]; infectious=[:I])
  m = EpidemicModel(ILM, g, pop, [:S], (0, 1), (acquire=1e-200, onset=1e-200))
  fit = MCMC(m, VisitSchedule([(1, 1)]), [true])
  h = History(g, m.initial, m.window, [Event(1, 1, :acquire, 0.25), Event(2, 1, :onset, 0.75)])
  start!(StableRNG(3), fit; history=h)
  d = first(fit.markov_chains).current
  status = conditional_status(fit, d, 1, 0.5)
  # Conditional on two effectively uniform ordered times, the numbers before
  # the midpoint have a Binomial(2, 1/2) law to floating-point precision.
  @test status.states[:S] ≈ 0.25
  @test status.states[:E] ≈ 0.5
  @test status.states[:I] ≈ 0.25
  @test status.ever ≈ 0.75

  # Even the shortest interval can have a representable acquisition
  # probability when rates differ greatly between marks.
  stop = nextfloat(0.0)
  m = EpidemicModel(ILM, g, pop, [:S], (0, stop), (acquire=1e280, onset=1e-200))
  fit = MCMC(m)
  start!(StableRNG(3), fit; history=History(g, m.initial, m.window))
  d = first(fit.markov_chains).current
  @test conditional_status(fit, d, 1).ever ≈ -expm1(-1e280 * stop)
end

@testset "Conditional status eligibility" begin
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=[1]))
  m = EpidemicModel(ILM, g, pop, [:S], (0, 1), (acquire=1.0, recover=1.0))
  h = History(g, m.initial, m.window)
  base = MCMC(m)
  start!(StableRNG(1), base; history=h)
  d = first(base.markov_chains).current
  callback = CallbackObservation((rng,h,p) -> true, (h,d,p) -> 0.0)
  legacy = EpidemicModel(ILM, g, pop, m.initial, m.window, m.rates; conditioning=:legacy)
  phylo = EpidemicModel(PhyloILM, g, pop, [:I], (0, 1),
                       (acquire=SourceRates(1.0, zeros(1, 1)), recover=1.0);
                       genetics=GeneticData(JC69(0.25), [SequenceSample(20, 1, 0.5, RNASeq("A"))]))
  for fit in (MCMC(phylo), MCMC(m; nmax=5), MCMC(m; constraints=[EventWindow(1, :acquire, 0.7)]),
              MCMC(m, callback, true), MCMC(legacy))
    @test !Pathogen._conditional_status_support(fit, 1)
    @test_throws ArgumentError conditional_status(fit, d, 1)
  end
  fit = MCMC(m, IndependentObservations(VisitSchedule([(1, 0)]), VisitSchedule([(1, 1)])),
             ([false], [true]))
  start!(StableRNG(3), fit; history=History(g, m.initial, m.window, [Event(10, 1, :acquire, 0.5)]))
  @test Pathogen._conditional_status_support(fit, 1)
  @test conditional_status(fit, first(fit.markov_chains).current, 1).infectious == 1
end

@testset "Conditional status rejects tied jumps in conditioned paths" begin
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:3))
  m = EpidemicModel(ILM, g, pop, fill(:S, 3), (0, 1), (acquire=1.0, recover=1.0))
  fit = MCMC(m; hidden=[1])
  h = History(g, m.initial, m.window, [Event(1, 2, :acquire, 0.5), Event(2, 3, :acquire, 0.5)];
              ties=:course)
  draw = HistoryDraw(h, fit.problem.parameters, nothing, replay(m, h))
  @test_throws ArgumentError conditional_status(fit, draw, 1)
end
