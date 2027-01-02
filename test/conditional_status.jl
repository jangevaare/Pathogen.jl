@testset "Positive transfer series for small and general generators" begin
  rng = StableRNG(9443)
  for n in (2,3,4,5,6,8)
    kernel = rand(rng,n,n) ./ n
    kernel[1,end] = 0
    orig = copy(kernel)
    result = Pathogen._status_dense_transfer(kernel)
    @test kernel == orig
    @test exp.(result) ≈ exp(kernel) rtol=1e-13
    @test result ≈ Pathogen._status_rare_transfer(log.(kernel)) atol=1e-13
  end
end

@testset "Conditional SIS probabilities include later visits and other paths" begin
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:3))
  external(p, pop, i, states, period) = period == 1 ? 0.5 : 0.4
  rates = (acquire=SourceRates(external, [0.0 1.0 2.0; 0.3 0.0 0.1; 0.0 0.0 0.0]),
           recover=0.5)
  m = EpidemicModel(ILM, g, pop, fill(:S, 3), (0, 1.5), rates; changes=[0.7])
  law = VisitSchedule([(1, 0.5), (1, 1.4)]; sensitivity=0.8, specificity=0.9)
  fit = MCMC(m, law, [false, true]; fixed_paths=Dict(3=>Event[]), constraints=[EventWindow(2, :acquire, 0.7)])
  events = [Event(1, 2, :acquire, 0.7), Event(2, 2, :recover, 1.2)]
  start!(StableRNG(7), fit; history=History(g, m.initial, m.window, events))
  d = first(fit.markov_chains).current
  empty = History(g, m.initial, m.window)
  foreign = HistoryDraw(empty, d.parameters, nothing, replay(m, empty))
  @test_throws ArgumentError conditional_status(fit, foreign, 1)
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

  # The reverse sweep must apply the jump at the change point with the
  # new period's rate, then use the old period for the preceding gap.
  early = conditional_status(fit, d, 1, 0.5)
  early_alpha = [1.0 0.0 0.0] * exp(0.5G(0.5, 3)) * Diagonal([0.9, 0.2, 0.9])
  early_beta = exp(0.2G(0.5, 3)) * Diagonal([0.4, 1.4, 0.4]) * beta
  early_mass = vec(early_alpha) .* early_beta
  @test early.infectious ≈ early_mass[2] / sum(early_mass)
  @test early.ever ≈ (early_mass[2] + early_mass[3]) / sum(early_mass)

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

@testset "Explicit status estimates check the other paths under this study" begin
  g = DiseaseGraph(SI)
  m = EpidemicModel(ILM, g, Population(DataFrame(id=1:2)), [:S,:S], (0.,1.),
                    (infection=RateFormula(:x),))
  p = (x=1.,)
  fit = MCMC(m, VisitSchedule([(2,1.)]), [true]; parameters=p, priors=(x=Uniform(0.,2.),))
  h = History(g, m.initial, m.window, [Event(1,2,:infection,0.4)])
  start!(StableRNG(5), fit; history=h)
  current = first(fit.markov_chains).current
  @test conditional_status(fit,current,1).ever ≈ -expm1(-1.)
  empty = History(g, m.initial, m.window)
  other = HistoryDraw(empty, p, nothing, replay(m,empty,p))
  @test_throws ArgumentError conditional_status(fit,other,1)
  outside = (x=2.5,)
  unsupported = HistoryDraw(h, outside, nothing, replay(m,h,outside))
  @test_throws ArgumentError conditional_status(fit,unsupported,1)
end

@testset "Conditional status includes all roster-dependent hazards" begin
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:3))
  acquire(p, pop, i, states, period) = i == 1 ? 1.0 : i == 3 ? 1e20 : 0.0
  recover(p, pop, i, states, period) = i == 2 ? (states[1] === :I ? 3.0 : 1.0) : 0.0
  m = EpidemicModel(ILM, g, pop, [:S, :I, :S], (0, 1), (acquire=acquire, recover=recover))
  h = History(g, m.initial, m.window, [Event(1, 2, :recover, 0.5)])
  fit = MCMC(m; fixed_paths=Dict(2=>h.events,3=>Event[]))
  start!(StableRNG(1), fit; history=h)
  d = first(fit.markov_chains).current
  # Before recovery, the other person's exit rate increases by 2
  # while person 1 is in I. Their jump favors I 3:1.
  A = [1.0 0.0] * exp(0.5 * [-1.0 1.0; 0.0 -2.0]) * Diagonal([1.0, 3.0])
  A *= exp(0.5 * [-1.0 1.0; 0.0 0.0])
  @test conditional_status(fit, d, 1).infectious ≈ A[2] / sum(A)
end

@testset "A perfect visit can select a rare path through many stages" begin
  # Completing n exponential stages by time t is equivalent to at
  # least n points of a Poisson process. Sum the small upper tail
  # directly. Subtracting the lower tail from one would lose it.
  pop = Population(DataFrame(id=[1]))
  for n in (7, 12)
    states = [Symbol("phase", j) for j in 0:n]
    labels = Tuple(Symbol("enter", j) for j in 1:n)
    edges = [Transition(labels[j], states[j], states[j+1]; acquisition=j==1) for j in 1:n]
    g = DiseaseGraph(states, edges; infectious=[last(states)])
    rates = NamedTuple{labels}(ntuple(_ -> 0.001, n))
    m = EpidemicModel(ILM, g, pop, [first(states)], (0.,1.), rates)
    schedule = VisitSchedule([(1,1.)]; positive_states=[last(states)])
    fit = MCMC(m, schedule, [true])
    events = [Event(j,1,labels[j],j/(n+1)) for j in 1:n]
    start!(StableRNG(31), fit; history=History(g,m.initial,m.window,events))
    result = conditional_status(fit,1,0.5; burnin=0)
    tail(x) = exp(-x)*sum(x^k/factorial(k) for k in n:20)
    @test result.infectious ≈ tail(0.0005)/tail(0.001) rtol=1.e-12
    @test result.ever ≈ 1-exp(-0.0005)*tail(0.0005)/tail(0.001) rtol=1.e-12
    @test sum(values(result.states)) ≈ 1
  end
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
    return MCMC(m; fixed_paths=Dict(2=>[Event(2,2,:acquire,0.5)]))
  end
  ilm = makefit(ILM)
  tn = makefit(TNILM)
  fail = makefit(TNILM; tnprior=TransmissionNetworkPrior([1.0, 0.0], ones(2, 2)))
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
  legacy = EpidemicModel(ILM, g, pop, m.initial, m.window, m.rates; conditioning=:first_event)
  phylo = EpidemicModel(PhyloILM, g, pop, [:I], (0, 1),
                       (acquire=SourceRates(1.0, zeros(1, 1)), recover=1.0);
                       genetics=GeneticData(JC69(0.25), [SequenceSample(20, 1, 0.5, RNASeq("A"))]))
  for fit in (MCMC(phylo), MCMC(m; nmax=5), MCMC(m; constraints=[EventWindow(1, :acquire, 0.7)]),
              MCMC(m, callback, true), MCMC(legacy; event_roster=h))
    @test !Pathogen._conditional_status_support(fit, 1)
    @test_throws ArgumentError conditional_status(fit, d, 1)
  end
  visits = IndependentObservations(VisitSchedule([(1, 0), (1, 1)]; sensitivity=0.8), VisitSchedule([(1, 1)]))
  fit = MCMC(m, visits, ([false, false], [true]))
  start!(StableRNG(3), fit; history=History(g, m.initial, m.window, [Event(10, 1, :acquire, 0.5)]))
  @test Pathogen._conditional_status_support(fit, 1)
  @test conditional_status(fit, first(fit.markov_chains).current, 1).infectious == 1
end

@testset "Conditional status rejects tied jumps in conditioned paths" begin
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:3))
  m = EpidemicModel(ILM, g, pop, fill(:S, 3), (0, 1), (acquire=1.0, recover=1.0))
  fit = MCMC(m)
  h = History(g, m.initial, m.window, [Event(1, 2, :acquire, 0.5), Event(2, 3, :acquire, 0.5)];
              ties=:course)
  draw = HistoryDraw(h, fit.problem.parameters, nothing, replay(m, h))
  @test_throws ArgumentError conditional_status(fit, draw, 1)
end

@testset "Wide status retains small costs after conditioning" begin
  pop = Population(DataFrame(id=1:2))
  g = DiseaseGraph([:S, :I, :U, :B, :D], [
    Transition(:acquire, :S, :I; acquisition=true),
    Transition(:escape, :S, :U),
    Transition(:other, :B, :D)]; infectious=[:I])
  survival(p, pop, j, states, period) = states[1] in (:S, :I) ? p.fast : 0.0

  # Survival in B contributes the same large cost to every reachable
  # focal path, even though an unused graph state has zero cost.
  m = EpidemicModel(ILM, g, pop, [:S, :B], (0, 1),
                    (acquire=1.0, escape=0.0, other=survival))
  fit = MCMC(m; parameters=(fast=1e20,), fixed_paths=Dict(2=>Event[]))
  start!(StableRNG(80), fit; history=History(g, m.initial, m.window))
  d = first(fit.markov_chains).current
  for t in (0.4, 1.0)
    status = conditional_status(fit, d, 1, t)
    @test status.ever ≈ -expm1(-t)
    @test status.infectious ≈ status.ever
    @test status.states[:U] == 0
  end

  # U is now reachable, but a hard visit removes all paths entering it.
  # In the remaining path density, S has an acquisition and an escape
  # hazard of one, while I is absorbing.
  m = EpidemicModel(ILM, g, pop, [:S, :B], (0, 1),
                    (acquire=1.0, escape=1.0, other=survival))
  visit = VisitSchedule([(1, 1.0)]; positive_states=[:S, :I])
  fit = MCMC(m, visit, [true]; parameters=(fast=1e20,), fixed_paths=Dict(2=>Event[]))
  start!(StableRNG(81), fit; history=History(g, m.initial, m.window))
  d = first(fit.markov_chains).current
  for t in (0.5, 1.0)
    status = conditional_status(fit, d, 1, t)
    @test status.ever ≈ -expm1(-2t) / (1 + exp(-2))
    @test status.infectious ≈ status.ever
  end

  extreme = MCMC(m, visit, [true]; parameters=(fast=1e200,), fixed_paths=Dict(2=>Event[]))
  start!(StableRNG(82), extreme; history=History(g, m.initial, m.window))
  @test_throws ArgumentError conditional_status(extreme, first(extreme.markov_chains).current, 1)
end

@testset "Wide status preserves relative costs on opposite sides of the query" begin
  pop = Population(DataFrame(id=1:2))
  g = DiseaseGraph([:X, :S, :I, :B, :D], [
    Transition(:choose_S, :X, :S),
    Transition(:choose_I, :X, :I; acquisition=true),
    Transition(:other, :B, :D),
    Transition(:extra, :B, :D)]; infectious=[:I])
  choose_S(p, pop, j, states, period) = period == 1 ? 1.0 : 0.0
  choose_I(p, pop, j, states, period) = period == 1 ? 3.0 : 0.0
  other(p, pop, j, states, period) =
    (period == 2 && states[1] === :S || period == 3 && states[1] === :I) ? 1e20 : 0.0
  extra(p, pop, j, states, period) = period == 3 && states[1] === :I ? 2.0 : 0.0
  m = EpidemicModel(ILM, g, pop, [:X, :B], (0, 0.75),
                    (choose_S=choose_S, choose_I=choose_I, other=other, extra=extra);
                    changes=[0.25, 0.5])
  visit = VisitSchedule([(1, 0.25)]; positive_states=[:S, :I])
  fit = MCMC(m, visit, [true]; fixed_paths=Dict(2=>Event[]))
  h = History(g, m.initial, m.window, [Event(1, 1, :choose_S, 0.125)])
  start!(StableRNG(83), fit; history=h)
  d = first(fit.markov_chains).current
  # The visit requires a choice in the first period. The large survival
  # costs cancel between periods. The extra cost of I is 2 * 0.25.
  odds = 3exp(-0.5)
  status = conditional_status(fit, d, 1, 0.5)
  @test status.infectious ≈ odds / (1 + odds)
  @test status.ever ≈ status.infectious
  @test status.states[:X] == 0
end

@testset "Status between adjacent event times" begin
  g = DiseaseGraph(SI)
  pop = Population(DataFrame(id=[1]))
  m = EpidemicModel(ILM,g,pop,[:S],(1.,nextfloat(1.)),(infection=2.0^52,))
  fit = MCMC(m)
  start!(StableRNG(995),fit;history=History(g,m.initial,m.window))
  d = first(fit.markov_chains).current
  mid = BigFloat(1) + eps(1.)/2
  @test conditional_status(fit,d,1,mid).ever ≈ -expm1(-0.5)
  plan = sampling_plan(fit,EverInfected(1;time=mid);strategy=:forward)
  @test posterior_estimates(fit,plan;burnin=0).estimate[1] ≈ -expm1(-0.5)
end

@testset "Keep query precision outside a higher-precision block" begin
  before, after = setprecision(BigFloat,512) do
    x = BigFloat(2)^(-300)
    (1-x,1+x)
  end
  pop = Population(DataFrame(id=[1]))
  g = DiseaseGraph(SI)
  m = EpidemicModel(ILM,g,pop,[:S],(0.,2.),(infection=1.,))
  fixed = MCMC(m;fixed_paths=History(m,[Event(8,1,:infection,1.)]))
  rng = StableRNG(721)
  start!(rng,fixed;history=History(g,m.initial,m.window,[Event(8,1,:infection,1.)]))
  q = EverInfected(1;time=before,estimator=:draw)
  @test q.time == before < 1
  @test posterior_estimates(fixed,sampling_plan(fixed,q);burnin=0).estimate == [0.0]
  later = EpidemicModel(ILM,g,pop,[:S],(1.,2.),(infection=1.,))
  fit = MCMC(later)
  start!(rng,fit;history=History(g,later.initial,later.window))
  @test conditional_status(fit,1,after;burnin=0).ever ≈ 2.0^-300
end
