using SparseArrays

@testset "Plan a fit from the scientific question" begin
  g = DiseaseGraph(:SIS)
  t = (0.,log(4.))
  m = EpidemicModel(ILM,g,Population(DataFrame(id=[1])),[:S],t,(acquire=0.5,recover=0.5))
  visit = VisitSchedule([(1,t[2])];sensitivity=0.8,specificity=0.9)
  fit = MCMC(m,visit,[false])
  ever = InferenceQuestion(:ever,1)
  infectious = InferenceQuestion(:infectious,1;time=t[2])
  count = InferenceQuestion(:episodes,1)
  date = InferenceQuestion(:date,1)
  plan = sampling_plan(fit,ever,infectious,count,date)
  @test plan.strategy === :conditional
  @test plan.estimators == [:conditional,:conditional,:draw,:draw]
  @test Pathogen._question_groups(fit,plan.questions,plan.estimators) == [[1,2],[3],[4]]
  @test first(plan.moves) isa ConditionalPath
  @test occursin("conditional",sprint(show,plan))
  @test_throws ArgumentError sampling_plan(fit;strategy=:dates)
  @test_throws ArgumentError sampling_plan(fit;strategy=:linked)
  @test_throws ArgumentError sampling_plan(fit,InferenceQuestion(:source,1,0))
  @test_throws ArgumentError sampling_plan(fit,InferenceQuestion(:date,1;estimator=:conditional))
  @test_throws ArgumentError InferenceQuestion(:order,1,1)
  @test_throws ArgumentError InferenceQuestion(:date,1;time=0.5)
  @test_throws ArgumentError InferenceQuestion(:episodes,1;episode=2)
  @test_throws ArgumentError InferenceQuestion(:source,1)
  rng = StableRNG(313)
  start!(rng,fit;history=History(g,[:S],t))
  initial = posterior_estimates(fit,plan;burnin=0)
  @test ismissing(initial.estimate[4])
  @test initial.trace[4] === :absent
  iterate!(rng,fit,25,plan)
  draws = question_draws(fit,plan)
  @test length(draws.value) == 100
  @test all(ismissing(v) || isfinite(v) for v in draws.value)
  result = posterior_estimates(fit,plan)
  @test result.estimate[1] ≈ 5/17
  @test result.estimate[2] ≈ 2/17
  @test result.trace[1] === :constant
  @test result.occurrence[4] == summary(fit).p_acquired[1]
  if result.occurrence[4] > 0
    @test result.estimate[4] ≈ summary(fit).mean_first_time[1]
  end

  # The same stream should give identical dates and missing values
  # whether histories are retained or only their answers are recorded.
  compact = typeof(fit)(fit.problem,deepcopy(fit.markov_chains))
  a,b = StableRNG(71),StableRNG(71)
  iterate!(a,fit,13,plan)
  streamed = question_draws!(b,compact,13,plan;every=2,save_every=6)
  actual = question_draws(fit,plan;burnin=26)
  @test isequal(streamed,actual[iseven.(actual.sweep),:])
  @test rand(a) == rand(b)
  @test first(compact.markov_chains).saved_sweeps[end-1:end] == [30,36]
  @test first(compact.markov_chains).iterations == 38
  @test first(compact.markov_chains).current.history.events == first(fit.markov_chains).current.history.events
  @test_throws ArgumentError question_draws!(b,compact,13,plan;every=0)
  @test_throws ArgumentError question_draws!(compact,0,plan)
  @test_throws ArgumentError question_draws!(compact,2,sampling_plan(compact))

  pinned = MCMC(m;constraints=[EventWindow(1,:acquire,0.5,0.5)])
  @test_throws ArgumentError sampling_plan(pinned,ever;strategy=:forward)
  @test_throws ArgumentError sampling_plan(pinned,InferenceQuestion(:ever,1;estimator=:conditional))
  @test sampling_plan(pinned,ever).estimators == [:draw]
  @test_throws ArgumentError iterate!(rng,pinned,1,plan)
end

@testset "Recording failures leave the previous chain intact" begin
  g = DiseaseGraph([:S,:I,:B,:D],[
    Transition(:acquire,:S,:I;acquisition=true),
    Transition(:die,:B,:D)];infectious=[:I])
  m = EpidemicModel(ILM,g,Population(DataFrame(id=1:2)),[:S,:B],(0.,1.),
                    (acquire=1.,die=(p,pop,i,s,k) -> s[1] === :I ? 1.e200 : 2.e200))
  fit = MCMC(m;hidden=[1])
  start!(StableRNG(151),fit;history=History(g,m.initial,m.window))
  plan = sampling_plan(fit,InferenceQuestion(:ever,1;estimator=:conditional);strategy=:forward)
  mc = first(fit.markov_chains)
  current = mc.current
  expected = rand(deepcopy(mc.chain_rng))
  @test_throws ArgumentError question_draws!(fit,4,plan;every=3,save_every=1)
  @test isempty(mc.stats) && iszero(mc.iterations) && mc.current === current
  @test mc.saved_sweeps == [0]
  @test rand(deepcopy(mc.chain_rng)) == expected
end

@testset "Plans respect model, evidence and fixed inputs" begin
  pop = Population(DataFrame(id=1:3))
  g, states, t = DiseaseGraph(:SIS), [:I,:S,:S], (0.,2.)
  h = History(g,states,t,[Event(1,2,:acquire,0.25),Event(2,3,:acquire,0.75)])
  W = ones(3,3)
  rates = (acquire=SourceRates(RateFormula(:ext),RateFormula(:beta)*W),
           recover=RateFormula(:recovery))
  priors = (ext=Gamma(2.,0.1),beta=Gamma(2.,0.3),recovery=Gamma(2.,0.2))
  p = (ext=0.2,beta=0.6,recovery=0.4)
  order = InferenceQuestion(:order,2,3)
  source = InferenceQuestion(:source,3,2)
  parameter = InferenceQuestion(:parameter,:beta)
  rng = StableRNG(402)
  # Two equivalent descriptions of exposure must both allow linked
  # dates and the direct pair update, even with fixed reporting delays.
  reports = DelayedReports([:acquire],Dict(2=>[(0.,2.)]);delay=Uniform(0.,1.))
  law = IndependentObservations(VisitSchedule([(3,2.)]),reports)
  for contact in (sparse(W)*RateFormula(:beta), FactorizedRates(1.,RateFormula(:beta)))
    parts = SourceRates(RateFormula(:ext),contact;candidates=[[2,3],[1,3],[1,2]])
    model = EpidemicModel(ILM,g,pop,states,t,(acquire=parts,recover=rates.recover))
    panel = MCMC(model,law,([true],[Report(2,0.5)]);priors=priors,parameters=p)
    plan = sampling_plan(panel,order)
    @test plan.strategy === :linked
    @test count(x -> x isa RateGibbs,plan.moves) == 2
    @test prepare_rates(model,h)(p) ≈ replay(model,h,p).epidemic
  end
  for family in (ILM,TNILM)
    m = EpidemicModel(family,g,pop,states,t,rates)
    fit = MCMC(m;hidden=[2,3],priors=priors,parameters=p)
    plan = sampling_plan(fit,order,source,parameter)
    @test plan.strategy === :linked
    localplan = sampling_plan(fit,order,source;strategy=:focused)
    @test :focused in Pathogen._pilot_strategies(fit,(order,source),nothing)
    @test length(localplan.moves) == length(plan.moves) + 2
    @test any(move -> move isa ConditionalPath,localplan.moves)
    @test any(x -> x isa WithSources,plan.moves) == (family === ILM)
    @test any(x -> x isa ConditionalPath,plan.moves)
    @test count(x -> x isa RateGibbs,plan.moves) == 2
    @test_throws ArgumentError sampling_plan(fit,InferenceQuestion(:parameter,:R0))
    start!(rng,fit;history=h)
    firstdraw = posterior_estimates(fit,plan;burnin=0)
    @test firstdraw.estimate ≈ [1.,0.6/1.4,0.6]
    origins = sampling_plan(fit,source,InferenceQuestion(:source,3,0),
                             InferenceQuestion(:source,3,1),InferenceQuestion(:source,3,1;episode=2))
    @test Pathogen._question_groups(fit,origins.questions,origins.estimators) == [[1,2,3],[4]]
    answers = question_draws(fit,origins;burnin=0)
    @test answers.value[1:3] ≈ [0.6,0.2,0.6]/1.4
    @test ismissing(answers.value[4])
    if family === ILM
      @test_throws ArgumentError sampling_plan(fit,InferenceQuestion(:source,3,2;estimator=:draw))
    end
    iterate!(rng,fit,5,plan)
    for d in first(fit.markov_chains).draws
      @test d.score ≈ replay(fit,d)
    end
    result = posterior_estimates(fit,plan)
    sm = source_probabilities(fit,3)
    @test result.occurrence[2] ≈ sm.occurrence
    if !ismissing(sm.probabilities)
      direct = sum([0.; [v for (key,v) in sm.probabilities if key !== nothing && key[1] == 2]])
      @test result.estimate[2] ≈ direct
    end
  end

  total = EpidemicModel(ILM,g,pop,states,t,(acquire=0.5,recover=0.5))
  @test sampling_plan(MCMC(total),order).strategy === :paired
  extras = sampling_plan(MCMC(total),order;strategy=:focused).moves[end-1:end]
  @test all(m -> m isa PairTimeMove && !m.linked && m.pair == (2,3),extras)
  @test_throws ArgumentError sampling_plan(MCMC(total),order,InferenceQuestion(:order,1,3);
                                           strategy=:focused)
  @test_throws ArgumentError sampling_plan(MCMC(total;hidden=[1,2]),order;strategy=:focused)
  # No acquisition can have a local parent. Planning never evaluates the callback.
  self_only = SourceRates(.5,(args...) -> error("Unexpected pair lookup");candidates=[[1],[2],[3]])
  for pressure in (SourceRates(.5,zeros(3,3)),SourceRates(.5,spzeros(3,3)),self_only,
                   SourceRates(.5,FactorizedRates(0.,1.)),SourceRates(.5,FactorizedRates(1.,zeros(3))))
    imports = EpidemicModel(TNILM,g,pop,states,t,(acquire=pressure,recover=.25))
    plan = recommend(MCMC(imports),order)
    @test !plan.assessment.capabilities.linked_moves
    @test plan.strategy === :paired
  end
  @test_throws ArgumentError sampling_plan(MCMC(total),order;strategy=:linked)
  @test isempty(sampling_plan(MCMC(total;hidden=Int[]),order).moves)
  @test sampling_plan(MCMC(total;hidden=Int[]),order).strategy === :fixed

  m = EpidemicModel(TNILM,g,pop,states,t,rates)
  uncertain = VisitSchedule([(2,2.)];sensitivity=(i,t,p)->1-exp(-p.beta))
  fit = MCMC(m,uncertain,[true];parameters=p,priors=priors)
  @test any(x -> x isa UpdateParameters,sampling_plan(fit).moves)
  @test !any(x -> x isa RateGibbs,sampling_plan(fit).moves)
  legacy = EpidemicModel(TNILM,g,pop,states,t,rates;conditioning=:legacy)
  @test sampling_plan(MCMC(legacy)).strategy === :dates
  @test_throws ArgumentError sampling_plan(MCMC(legacy);strategy=:forward)
end

@testset "Only reuse status answers across draws with fixed inputs" begin
  g, t = DiseaseGraph(:SIS), (0.,1.)
  calls = Ref(0)
  rate(p,pop,i,states,k) = (calls[] += 1; p.beta)
  m = EpidemicModel(ILM,g,Population(DataFrame(id=[1])),[:S],t,(acquire=rate,recover=.5))
  q = (InferenceQuestion(:ever,1),InferenceQuestion(:infectious,1))
  h = History(g,m.initial,t)
  rng = StableRNG(125)
  fit = MCMC(m;parameters=(beta=.4,))
  start!(rng,fit,2;history=h)
  iterate!(rng,fit,3)
  calls[] = 0
  exact = conditional_status(fit,first(fit.markov_chains).current,1)
  one = calls[]
  calls[] = 0
  out = posterior_estimates(fit,sampling_plan(fit,q...))
  @test out.estimate ≈ [exact.ever,exact.infectious]
  @test calls[] == one > 0

  varied = MCMC(m;parameters=(beta=.4,),priors=(beta=Gamma(2.,1.),))
  for beta in (.4,1.)
    start!(rng,varied;history=h,parameters=(beta=beta,))
  end
  qs = (q...,InferenceQuestion(:ever,1;time=.25))
  data = question_draws(varied,sampling_plan(varied,qs...);burnin=0)
  for (chain,beta) in enumerate((.4,1.))
    @test data.value[data.chain.==chain] ≈
      [1-exp(-beta),beta/(beta+.5)*(1-exp(-beta-.5)),1-exp(-beta*.25)]
  end

  # The perfect positive at 0.5 guarantees acquisition. With no later
  # exposure, infection at 1 requires surviving the next half time unit.
  acquire = (p,pop,i,s,k) -> k == 1 ? 1.0 : 0.0
  rates = (acquire=acquire,recover=RateFormula(:gamma))
  model = EpidemicModel(ILM,g,m.population,[:S],t,rates;changes=[.5])
  known = MCMC(model,VisitSchedule([(1,.5)]),[true];parameters=(gamma=1.,),
               priors=(gamma=Gamma(2.,1.),))
  path = History(g,[:S],t,[Event(1,1,:acquire,.25)])
  for gamma in (1.,2.)
    start!(rng,known;history=path,parameters=(gamma=gamma,))
  end
  expected = exp.(-.5 .* [1.,2.])
  for (order,index) in ((q,2),(reverse(q),1))
    plan = sampling_plan(known,order...)
    values = question_draws(known,plan;burnin=0).value
    @test values[index:2:end] ≈ expected
    @test values[3-index:2:end] ≈ ones(2)
    result = posterior_estimates(known,plan;burnin=0)
    @test result.estimate[index] ≈ sum(expected)/2
    @test result.trace[index] === :varied
  end
end

@testset "Plan a one-pass SIR analysis" begin
  pop = Population(DataFrame(id=1:3))
  constant = (p,pop,i)->1.0
  rf = RiskFunctions{SIR}((p,pop,i)->p[1],constant,(p,pop,i,j)->1.0,constant,constant)
  priors = RiskPriors{SIR}(UnivariateDistribution[Uniform(0.1,1.)],
                           (UnivariateDistribution[] for _ in 1:4)...)
  obs = EventObservations{SIR}([-Inf,2.,3.],[6.,7.,8.])
  fit = MCMC(obs,EventExtents{SIR}(1.,2.),pop,[:I,:S,:S],rf,priors)
  plan = sampling_plan(fit,InferenceQuestion(:order,2,3),InferenceQuestion(:parameter,:ϵ₁))
  @test_throws ArgumentError sampling_plan(fit,InferenceQuestion(:date,2;episode=2))
  @test_throws ArgumentError estimate_Rt(fit,0:3,[1.])
  manual = sampling_plan(fit;strategy=:sir,reversals=3,link_rate=1.2)
  @test first(manual.moves).reversals == 3 && first(manual.moves).link_rate == 1.2
  @test_throws ArgumentError sampling_plan(fit;strategy=:course,reversals=1)
  @test plan.strategy === :sir
  @test first(plan.moves).reversals == 2
  @test plan.path_attempts == 0
  @test plan.schedule isa Schedule
  @test sampling_plan(fit,Schedule(first(plan.moves))).moves == plan.moves
  @test_throws ArgumentError sampling_plan(fit,Schedule(ConditionalPath()))
  @test_throws ArgumentError sampling_plan(fit,Schedule(0.1,ResamplePath()))
  zero_risk = RiskFunctions{SIR}((p,pop,i)->0.,constant,(p,pop,i,j)->0.,constant,constant)
  impossible = MCMC(obs,EventExtents{SIR}(1.,2.),pop,[:I,:S,:S],zero_risk,priors)
  for n in (1,2)
    @test_throws Pathogen.StartExhausted start!(StableRNG(1),impossible,n;
                                               attempts=2,distributed=false,progress=false)
    @test isempty(impossible.markov_chains)
  end
  @test_throws ArgumentError start!(impossible;attempts=0,progress=false)
  localplan = sampling_plan(fit,InferenceQuestion(:order,2,3);strategy=:focused)
  @test last(localplan.options.extra_moves).pair == (2,3)
  @test localplan.options.extra_moves[4].width ≈ first(localplan.moves)/5
  @test :focused in Pathogen._pilot_strategies(fit,localplan.questions,nothing)
  @test sampling_plan(fit;strategy=:course).options.event_batches == 1
  @test sampling_plan(fit;strategy=:wide,event_batches=3).options.event_batches == 3
  @test_throws ArgumentError sampling_plan(fit;strategy=:course,event_batches=0)
  @test_throws ArgumentError sampling_plan(fit;strategy=:sir,event_batches=1)
  @test_throws ArgumentError sampling_plan(fit;strategy=:coupled)
  many = Population(DataFrame(id=1:20))
  onsets = [-Inf;collect(2.:20.)]
  reports = EventObservations{SIR}(onsets,collect(3.:22.))
  large = MCMC(reports,EventExtents{SIR}(1.,2.),many,[:I;fill(:S,19)],rf,priors)
  @test sampling_plan(large;strategy=:course).options.event_batches == 4
  rng = StableRNG(1333)
  start!(rng,fit;attempts=5,progress=false)
  iterate!(rng,fit,3,plan;progress=false)
  @test posterior_estimates(fit,plan).estimate[1] == 1.0
  iterate!(rng,fit,1,Schedule(0.1;event_batches=0);progress=false)
  @test first(fit.markov_chains).current.score ≈ replay(fit,first(fit.markov_chains).current)
  offered = fill(.02,1,1)
  manual_sweep = Schedule(.1;risk_covariance=offered,event_batches=2)
  offered[1] = 0.
  @test first(sampling_plan(fit,manual_sweep).moves)[1] == .02
  # Only the fit tells us whether zero variance fixes a parameter by mistake.
  zero_variance = Schedule(0.1;risk_covariance=offered)
  @test_throws ArgumentError sampling_plan(fit,zero_variance)
  fixed = DiscreteNonParametric([0.4],[1.0])
  fixed_priors = RiskPriors{SIR}(UnivariateDistribution[fixed],
                                (UnivariateDistribution[] for _ in 1:4)...)
  fixed_fit = MCMC(fit;risk_priors=fixed_priors)
  @test iszero(first(sampling_plan(fixed_fit,zero_variance).moves)[1])
  @test_throws ArgumentError sampling_plan(fixed_fit,manual_sweep)
  @test_throws DimensionMismatch sampling_plan(fit,Schedule(.1;risk_covariance=ones(0,0)))
  @test_throws ArgumentError iterate!(fit,1,manual_sweep;extra_moves=())
  iterate!(rng,first(fit.markov_chains),fit,1,manual_sweep;adapt_cov=0,progress=false)
  @test first(fit.markov_chains).current.score ≈ replay(fit,first(fit.markov_chains).current)
  choice = recommend(fit,Before(2,3))
  @test choice.assessment.capabilities.exact_sir_dates
  sampled = infer(rng,fit,choice;warmup=1,sweeps=2)
  @test first(posterior_estimates(sampled).estimate) == 1.
  @test Pathogen._model_only(sampled).plan === nothing
  @test first(sampled.markov_chains).saved_sweeps == [0,2,3]
end

@testset "Check rate assumptions before choosing a schedule" begin
  rng = StableRNG(1002)
  g, initial, t = DiseaseGraph(:SIS), [:I,:S], (0.,2.)
  pop = Population(DataFrame(id=1:2))
  h = History(g,initial,t,[Event(1,1,:recover,1.)])
  m = EpidemicModel(ILM,g,pop,initial,t,
        (acquire=RateFormula(:outside),recover=RateFormula(:gamma)))
  for x in (0.,1.e-80)
    fit = MCMC(m;parameters=(outside=x,gamma=1.),priors=(gamma=Gamma(1.,1.),),hidden=Int[])
    p = sampling_plan(fit,InferenceQuestion(:parameter,:gamma))
    # A fixed zero removes one risk. A very small but positive rate
    # still makes the ordinary replay the safer parameter update.
    @test iszero(x) ? first(p.moves) isa RateGibbs : first(p.moves) isa UpdateParameters
    start!(rng,fit;history=h)
    iterate!(rng,fit,3,p)
    @test all(d -> replay(fit,d) ≈ d.score,first(fit.markov_chains).draws)
  end
  rates = (acquire=RateFormula(:a)+RateFormula(:b)+RateFormula(:c),recover=1.)
  prior = Gamma(2.,1.)
  m = EpidemicModel(ILM,g,pop,initial,t,rates;changes=[.2,.4,.5])
  fit = MCMC(m;parameters=(a=.2,b=.3,c=.4),priors=(a=prior,b=prior,c=prior),hidden=Int[])
  plan = sampling_plan(fit)
  @test first(plan.moves) isa RateScale
  @test last(plan.moves) isa UpdateParameters
  start!(rng,fit;history=h)
  mc = first(fit.markov_chains)
  step = Pathogen._prepare_move(mc,fit.problem,first(plan.moves),1)
  limit = Pathogen._profile_capacity(Pathogen._rate_basis(m))
  @test Pathogen._history_step(mc,fit.problem,step,1,h,limit) === step
  large = Pathogen._history_step(mc,fit.problem,step,1,h,0)
  @test large.move isa UpdateParameters
  @test large.stats.kind === :mh
  d = Pathogen._apply_step(rng,large,fit.problem,mc.current,LikelihoodWorkspace(m),0)
  @test d.score ≈ replay(fit,d)
  iterate!(rng,fit,4,plan)
  @test all(d -> replay(fit,d) ≈ d.score,first(fit.markov_chains).draws)
  hidden = MCMC(m;parameters=(a=.2,b=.3,c=.4))
  q = InferenceQuestion(:ever,1)
  @test sampling_plan(hidden,q;max_grid=3).strategy === :forward
  @test_throws ArgumentError sampling_plan(hidden,q;strategy=:conditional,max_grid=3)
end

@testset "Plan for the fixed dates in a conditional path" begin
  g = DiseaseGraph(SI)
  pop = Population(DataFrame(id=1:2))
  m = EpidemicModel(ILM,g,pop,[:S,:S],(0.,1.),(infection=.5,);changes=[.25])
  q = InferenceQuestion(:ever,1)
  visits = VisitSchedule([(1,0.),(1,.25),(1,.5),(1,1.),(2,.6)];sensitivity=.8,specificity=.9)
  data = falses(5)
  fit = MCMC(m,visits,data)
  # Each person has three fixed boundaries. The first visit is at entry
  # and the second coincides with a rate change.
  plan = sampling_plan(fit,q;max_grid=2)
  @test plan.strategy === :forward
  @test_throws ArgumentError sampling_plan(fit,q;strategy=:conditional,max_grid=2)
  @test sampling_plan(fit,q;max_grid=3).strategy === :conditional
  rng = StableRNG(802)
  start!(rng,fit;history=History(g,m.initial,m.window))
  iterate!(rng,fit,2,plan)
  @test all(d -> replay(fit,d) ≈ d.score,first(fit.markov_chains).draws)

  bound = MCMC(m,visits,data;constraints=[EventWindow(1,:infection,.25,.9)])
  @test sampling_plan(bound,q;max_grid=3).strategy === :forward
  @test sampling_plan(bound,q;max_grid=4).strategy === :conditional
  pin = MCMC(m,visits,data;constraints=[EventWindow(1,:infection,.9)])
  @test_throws ArgumentError sampling_plan(pin,q;max_grid=3)
  # Visits of fixed people do not split a hidden person's trajectory.
  known = MCMC(m,VisitSchedule([(2,.2),(2,.4)]),falses(2);hidden=[1])
  @test sampling_plan(known,q;max_grid=2).strategy === :conditional
end

@testset "Genetic plans keep parents and sequence evidence" begin
  rng = StableRNG(88)
  g, initial, t = DiseaseGraph(SI), [:I,:S,:S], (0.,3.)
  pop = Population(DataFrame(id=1:3))
  rates = (infection=SourceRates(RateFormula(:outside),RateFormula(:beta)*ones(3,3)),)
  samples = [SequenceSample(1,2,3.,RNASeq("AC")),SequenceSample(2,3,3.,RNASeq("GC"))]
  m = EpidemicModel(PhyloILM,g,pop,initial,t,rates;genetics=GeneticData(JC69(.15),samples))
  h = History(g,initial,t,[Event(1,2,:infection,.5),Event(2,3,:infection,1.25)])
  priors = (outside=Gamma(2.,.1),beta=Gamma(2.,.2))
  fit = MCMC(m;hidden=[2,3],parameters=(outside=.15,beta=.5),priors=priors)
  plan = sampling_plan(fit,InferenceQuestion(:source,3,2),InferenceQuestion(:infectious,3))
  @test plan.strategy === :linked
  @test plan.estimators == [:conditional,:draw]
  @test any(m -> m isa RateGibbs && m.condition_on_network,plan.moves)
  dated = GeneticData(JC69(.15),[SequenceSample(1,2,2.,RNASeq("AC"))])
  early = EpidemicModel(PhyloILM,g,pop,initial,t,rates;genetics=dated)
  sampled = MCMC(early;hidden=[2,3],parameters=(outside=.15,beta=.5))
  @test sampling_plan(sampled;max_grid=1).strategy === :forward
  @test sampling_plan(sampled;max_grid=2).strategy === :conditional
  uncertain_clock = EpidemicModel(PhyloILM,g,pop,initial,t,rates;
                                  genetics=GeneticData(q -> JC69(q.beta),samples))
  coupled = MCMC(uncertain_clock;hidden=[2,3],parameters=(outside=.15,beta=.5),priors=priors)
  @test !any(move -> move isa RateGibbs,sampling_plan(coupled).moves)
  @test last(plan.moves) isa ResampleSources
  start!(rng,fit;history=h)
  iterate!(rng,fit,4,plan)
  for d in first(fit.markov_chains).draws
    @test d.score.genetic < 0
    @test d.score ≈ replay(fit,d)
  end
  p = source_probabilities(fit,3)
  reference = get(p.probabilities,(2,1),0.)
  @test posterior_estimates(fit,plan).estimate[1] ≈ reference
end
