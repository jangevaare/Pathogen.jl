@testset "Conditional status integrates the whole SI report window" begin
  pop = Population(DataFrame(id=[1]))
  m = ILM(pop,SI(SourceRates(.4,zeros(1,1)));initial=[:S],window=(0.,2.))
  h = History(m,[Event(1,:S=>:I,1.)])
  fit = MCMC(m;constraints=CaseReports([2.];delay=(0.,2.)))
  start!(StableRNG(1546),fit;history=h)
  draw = only(fit.markov_chains).current
  @test model_capabilities(fit).exact_status_people == 1
  for t in (0.,.5,1.,1.75,2.)
    status = conditional_status(fit,draw,1,t)
    reference = expm1(-.4t)/expm1(-.8)
    @test status.ever == status.infectious == status.states[:I]
    @test status.infectious ≈ reference
    @test status.states[:S] ≈ 1 - reference
  end
  qs = (InfectiousAt(1,.5),EverInfected(1;time=.5),InfectiousAt(1,.5;estimator=:draw))
  plan = sampling_plan(fit,qs...)
  @test plan.estimators == [:conditional,:conditional,:draw]
  a,b,c = posterior(fit,qs;burnin=0)
  @test a.draws.value == b.draws.value
  @test only(a.draws.value) ≈ expm1(-.2)/expm1(-.8)
  @test only(c.draws.value) == 0
  @test a.distribution.probabilities ≈ [1-only(a.draws.value),only(a.draws.value)]
  @test conditional_status(fit,1,.5;burnin=0).ever == only(a.draws.value)
  pinned = MCMC(m;constraints=CaseReports([1.]))
  @test !Pathogen._conditional_status_support(pinned,1)
  @test_throws ArgumentError conditional_status(pinned,draw,1)
end

@testset "Another acquisition can restrict the support of a reported SI date" begin
  pop = Population(DataFrame(id=1:2))
  cases = CaseReports([2.,1.];delay=(0.,2.))
  # Before the second person's jump, delaying acquisition by one
  # unit adds 1 to outside exposure and subtracts 1 from pair exposure.
  pair = [0. 1.;0. 0.]
  for spark in (0.,2.), candidates in (nothing,[Int[],[1]])
    rates = SourceRates([1.,spark],pair;candidates)
    m = TNILM(pop,SI(rates);initial=[:S,:S],window=(0.,2.))
    h = History(m,[Event(1,:S=>:I,.25),Event(2,:S=>:I,1.)])
    fit = MCMC(m;constraints=cases)
    one,two = EpisodeID(1,1),EpisodeID(2,2)
    # The jump at 1 is impossible without person 1 if the second
    # outside rate is zero. Otherwise either parent is supported.
    parents = iszero(spark) ? (one,) : (one,nothing)
    for parent in parents
      sources = [Transmission(one,nothing),Transmission(two,parent)]
      draw = operator_draw(fit,h,sources)
      p = (spark+1)/(spark+1-spark*expm1(-1.))
      @test conditional_status(fit,draw,1,.5).infectious ≈ .5p
      @test conditional_status(fit,draw,1,1.).ever ≈ p
    end
  end
  # A supplied history can lack support even outside the report window.
  valid = ILM(pop,SI(SourceRates(1.,pair));initial=[:S,:S],window=(0.,2.))
  wrong = ILM(pop,SI(SourceRates([1.,0.],zeros(2,2)));initial=[:S,:S],window=(0.,2.))
  reports = CaseReports([1.,2.];delay=(0.,.5))
  h = History(valid,[Event(1,:S=>:I,.6),Event(2,:S=>:I,1.8)])
  draw = operator_draw(MCMC(valid;constraints=reports),h)
  @test_throws ArgumentError conditional_status(MCMC(wrong;constraints=reports),draw,1,.75)

  # The supplied date for person 1 can have zero support under
  # different rates, yet earlier dates still explain person 2's jump.
  later = History(valid,[Event(1,:S=>:I,1.5),Event(2,:S=>:I,1.)])
  other = operator_draw(MCMC(valid;constraints=cases),later)
  strict = ILM(pop,SI(SourceRates([1.,0.],pair));initial=[:S,:S],window=(0.,2.))
  fit = MCMC(strict;constraints=cases)
  @test conditional_status(fit,other,1,.5).ever ≈ .5
  @test conditional_status(fit,other,1,2.).ever == 1.
  # A cycle with no outside pressure has no supported first jump.
  cycle = ILM(pop,SI(SourceRates(0.,ones(2,2)));initial=[:S,:S],window=(0.,2.))
  @test_throws ArgumentError conditional_status(MCMC(cycle;constraints=cases),other,1,0.)
  # Here the source appears exactly at the upper endpoint. No positive
  # duration inside the window has a possible parent.
  early = CaseReports([1.,1.];delay=(0.,1.))
  previous = History(valid,[Event(1,:S=>:I,.5),Event(2,:S=>:I,1.)])
  only_late = ILM(pop,SI(SourceRates([0.,1.],ones(2,2)));initial=[:S,:S],window=(0.,2.))
  foreign = operator_draw(MCMC(valid;constraints=early),previous)
  @test_throws ArgumentError conditional_status(MCMC(only_late;constraints=early),foreign,1,.25)
end

@testset "Status keeps small differences and fractional query times" begin
  pop = Population(DataFrame(id=1:3))
  pair = zeros(3,3)
  pair[1,2],pair[1,3] = 1.e20,1.
  m = ILM(pop,SI(SourceRates([1.e20,0.,0.],pair));initial=fill(:S,3),window=(0.,2.))
  fit = MCMC(m;constraints=CaseReports([2.,nothing,nothing];delay=(0.,2.)))
  draw = operator_draw(fit,History(m,[Event(1,:S=>:I,.5)]))
  @test conditional_status(fit,draw,1,1.).ever ≈ 1/(1+exp(1.))

  # A query strictly inside two adjacent floating-point dates.
  t = (big(1.)+big(nextfloat(1.)))/2
  piece = Pathogen._TimeSegment(1.,nextfloat(1.),0.,Pathogen._RateSum())
  @test collect(Pathogen._segment_status([piece],t)) ≈ [.5,.5]
end


@testset "Bounded SI and entry cases share a status reader" begin
  pop = Population(DataFrame(id=1:3))
  rates = SourceRates(.7,ones(3,3))
  cases = CaseReports([nothing,2.,nothing];delay=(0.,2.))
  initial = [:I,:S,:S]
  window = (0.,2.)
  m = ILM(pop,SI(rates);initial,window)
  h = History(m,[Event(2,:S=>:I,1.)])
  fit = MCMC(m;constraints=cases)
  start!(StableRNG(7712),fit;history=h)
  @test model_capabilities(fit).exact_status_people == 2
  qs = (InfectiousAt(1,1.),EverInfected(1),InfectiousAt(2,.5),
        InfectiousAt(2,1.),InfectiousAt(3,1.))
  plan = sampling_plan(fit,qs...)
  @test plan.estimators == [:conditional,:conditional,:conditional,:conditional,:draw]
  values = question_draws(fit,plan;burnin=0).value
  # Waiting for 2 adds 1.7 to the exit rate, but delays the pressure
  # of 1 on the third person. The net rate is 0.7.
  @test values ≈ [1.,0.,expm1(-.35)/expm1(-1.4),expm1(-.7)/expm1(-1.4),0.]
  @test Pathogen._known_constant(fit,qs[end],:draw)
  @test Pathogen._known_constant(fit,InfectiousAt(2,0.),:conditional)
  @test !Pathogen._known_constant(fit,qs[3],:conditional)

  # The bounded-path shortcut cannot omit scheduled changes or
  # dependencies on a third person's state.
  for other in (ILM(pop,SI(rates);initial,window,changes=[.5]),
                ILM(pop,SI(SourceRates(.7,(p,pop,i,j,s,k)->s[3]===:S ? 1. : 2.));initial,window))
    study = MCMC(other;constraints=cases)
    @test !Pathogen._conditional_status_support(study,2)
    @test sampling_plan(study,qs[3]).estimators == [:draw]
    @test_throws ArgumentError sampling_plan(study,InfectiousAt(2,.5;estimator=:conditional))
  end
end
