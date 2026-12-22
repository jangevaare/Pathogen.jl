@testset "Pilot errors include gaps between episodes" begin
  # Two batches with influences [-2,0] and [0,2] have means -1 and 1.
  values = reshape(Union{Float64,Missing}[1.,missing,missing,3.],4,1)
  a = Pathogen._batch_errors(values,2)
  @test a.mean == 2.
  @test a.occurrence == .5
  @test a.mcse ≈ 1.
  @test ismissing(a.occurrence_mcse)  # half the rows in every batch
  # Complete disagreement between two otherwise flat chains.
  v = Pathogen._batch_errors([zeros(4) ones(4)],2)
  @test v.mcse == .5
  @test v.flat
  @test ismissing(Pathogen._batch_errors(fill(missing,4,1),2).mean)
end

@testset "Warn when a precise pilot gives a different answer" begin
  # Compare questions in order, including two with the same label.
  r = DataFrame(candidate=repeat([1,2,3],inner=2),question=fill("date",6),
                trace=[:varying,:varying,:varying,:varying,:flat,:absent],
                estimate=[.38,.51,.45,.53,.2,missing],mcse=[.006,.01,.009,.01,missing,missing],
                occurrence=[1.,.7,1.,.9,1.,0.],occurrence_mcse=[0.,.01,0.,.01,0.,0.])
  notes = String[]
  Pathogen._pilot_agreement!(notes,r,2,2)
  @test length(notes) == 2
  @test occursin("2 and 1 disagree on the estimate",notes[1])
  @test occursin("occurrence probability",notes[2])
  r.mcse[1] = .02
  r.occurrence[2] = .88
  empty!(notes)
  Pathogen._pilot_agreement!(notes,r,1,2)
  @test isempty(notes)
end

@testset "An all-present pilot needs evidence for the denominator" begin
  g = DiseaseGraph(:SIS)
  m = EpidemicModel(ILM,g,Population(DataFrame(id=1:2)),[:S,:S],(0.,1.),
                    (acquire=SourceRates(2.,ones(2,2)), recover=0.3))
  day = InferenceQuestion(:date,1)
  who = InferenceQuestion(:source,1,2)
  order = InferenceQuestion(:order,1,2)
  values = reshape(collect(0.1:0.1:0.8),8,1)
  score(fit,q) = Pathogen._pilot_error(fit,q,q.kind === :source ? :conditional : :draw,
                                         values,2,1.)
  # No tests. The first acquisition occurs with probability less
  # than one, even though every draw supplied to the pilot has one.
  for q in (day,who,order)
    a = score(MCMC(m),q)
    @test a.flag === :insufficient && isinf(a.error)
    @test a.v.occurrence == 1 && ismissing(a.v.occurrence_mcse)
  end
  fixed = MCMC(m;hidden=[2])
  @test score(fixed,day).flag === :varying
  @test score(fixed,order).flag === :insufficient
  second = EventWindow(1,:acquire,0.2,0.9;occurrence=2)
  bounded = MCMC(m;constraints=[second,EventWindow(2,:acquire,0.,1.)])
  @test score(bounded,order).flag === :varying
  @test score(bounded,who).v.occurrence_mcse == 0
  for specificity in (1.,0.999)
    fit = MCMC(m,VisitSchedule([(1,0.5)];specificity=specificity),[true])
    @test (score(fit,day).flag === :varying) == (specificity == 1.)
    @test score(fit,InferenceQuestion(:date,1;episode=2)).flag === :insufficient
    @test !Pathogen._known_constant(fit.problem,InferenceQuestion(:ever,1;time=.4),:draw)
    @test Pathogen._known_constant(fit.problem,InferenceQuestion(:ever,1;time=.5),:draw) ==
          (specificity == 1.)
  end
  entry = EpidemicModel(ILM,g,m.population,[:I,:S],m.window,m.rates)
  present = MCMC(entry,VisitSchedule([(1,0.5)]),[true])
  @test score(present,day).flag === :insufficient
end

@testset "Warmup pilots have no access to production state" begin
  t = (0.,log(4.))
  m = EpidemicModel(ILM,DiseaseGraph(:SIS),Population(DataFrame(id=[1])),[:S],t,
                    (acquire=0.5,recover=0.5))
  fit = MCMC(m,VisitSchedule([(1,t[2])];sensitivity=.8,specificity=.9),[false])
  q = InferenceQuestion(:ever,1)
  @test_throws ArgumentError tune_sampler(StableRNG(9),fit,q)
  rng = StableRNG(100)
  start!(rng,fit,2;history=History(m.graph,m.initial,t))
  snapshot = deepcopy(fit)
  result = tune_sampler(rng,fit,q;warmup=3,sweeps=12,batches=3)
  @test result.ranked
  @test result.plan.frozen
  @test result.plan.estimators == [:conditional]
  @test length(result.comparisons.strategy) == 4
  @test all(x -> x in (:forward,:conditional),result.timing.strategy)
  @test all(==(12),result.moves.attempts)
  @test all(==(12),result.timing.hidden_attempts_per_person)
  @test all(==(0.0),result.timing.expected_unattempted_fraction)
  @test Pathogen._untouched(3,2) ≈ 4/9
  grouped = tune_sampler(StableRNG(10),fit,q,InferenceQuestion(:infectious,1);
                         warmup=3,sweeps=12,batches=3)
  @test grouped.ranked && grouped.plan.estimators == [:conditional,:conditional]
  @test grouped.comparisons.estimate[1:2] ≈ [5/17,2/17]
  for (mc,old) in zip(fit.markov_chains,snapshot.markov_chains)
    @test mc.iterations == 0
    @test length(mc.draws) == 1
    @test mc.current.history.events == old.current.history.events
    @test isempty(mc.stats) && isempty(mc.tuning)
    @test rand(deepcopy(mc.chain_rng)) == rand(deepcopy(old.chain_rng))
  end
  @test_throws ArgumentError iterate!(rng,fit,1,result.plan;adapt_until=5)
  @test_throws ArgumentError tune_sampler(rng,fit,q;strategies=[:linked])
  iterate!(rng,fit,4,result.plan)
  @test posterior_estimates(fit,result.plan).estimate[1] ≈ 5/17
  @test all(c -> c.iterations == 4,fit.markov_chains)
  # A frozen plan never closes over other chains or retained draws.
  continued = typeof(fit)(fit.problem,deepcopy(fit.markov_chains))
  iterate!(fit,3,result.plan;distributed=false)
  iterate!(continued,2,result.plan;distributed=true)
  iterate!(continued,1,result.plan;distributed=false)
  streamed = typeof(fit)(fit.problem,deepcopy(fit.markov_chains))
  rows = question_draws!(streamed,4,result.plan;distributed=true,every=3)
  @test rows.sweep == [9,9] && rows.chain == [1,2]
  @test rows.value ≈ fill(5/17,2)
  @test all(mc -> mc.iterations == 11 && last(mc.saved_sweeps) == 7,streamed.markov_chains)
  for (a,b) in zip(fit.markov_chains,continued.markov_chains)
    @test a.saved_sweeps == b.saved_sweeps == 0:7
    @test [d.history.events for d in a.draws] == [d.history.events for d in b.draws]
    @test all(d -> isapprox(replay(fit,d),d.score;atol=1e-10),a.draws)
  end
end

@testset "Pilot covariance freezes across continuation" begin
  m = EpidemicModel(ILM,DiseaseGraph(SI),Population(DataFrame(id=1:2)),[:S,:S],(0.,3.),
                    (infection=(p,pop,i,s,k)->p.rate,))
  fit = MCMC(m;parameters=(rate=0.4,),priors=(rate=Gamma(2.,0.2),),hidden=Int[])
  rng = StableRNG(271)
  h = History(m.graph,m.initial,m.window,[Event(1,1,:infection,2.)])
  start!(rng,fit,2;history=h)
  q = InferenceQuestion(:parameter,:rate)
  pilot = tune_sampler(rng,fit,q;warmup=12,sweeps=16,batches=4)
  plan = pilot.plan
  @test plan.path_attempts == 0
  @test_throws ArgumentError sampling_plan(fit,q;path_attempts=2)
  @test first(plan.moves).covariance isa Matrix
  @test isposdef(first(plan.moves).covariance)
  @test isempty(first(fit.markov_chains).tuning)
  @test_throws ArgumentError tune_sampler(rng,fit,q;sweeps=3,batches=3)
  @test_throws ArgumentError tune_sampler(rng,fit;warmup=8,sweeps=8,batches=4)
  not_seen = InferenceQuestion(:date,2)
  inconclusive = tune_sampler(rng,fit,not_seen;warmup=2,sweeps=6,batches=3)
  @test !inconclusive.ranked
  @test inconclusive.comparisons.trace == [:absent]
  continuous = typeof(fit)(fit.problem,deepcopy(fit.markov_chains))
  iterate!(rng,continuous,9,plan)
  iterate!(rng,fit,3,plan)
  iterate!(rng,fit,6,plan)
  for (a,b) in zip(fit.markov_chains,continuous.markov_chains)
    @test a.current.parameters == b.current.parameters
    @test a.tuning[1].covariance == first(plan.moves).covariance
    @test a.tuning[1].covariance !== b.tuning[1].covariance
    @test a.saved_sweeps == 0:9
  end
end

@testset "Avoid optimistic precision from rare or missing episodes" begin
  single = reshape(Union{Missing,Float64}[missing,missing,missing,2.0],4,1)
  sparse = Pathogen._batch_errors(single,2)
  @test ismissing(sparse.mcse) && sparse.sparse
  @test sparse.occurrence == 0.25
  same = Pathogen._batch_errors(reshape(Union{Missing,Float64}[2.,missing,missing,2.],4,1),2)
  @test same.flat && !same.sparse
  wide = Pathogen._batch_errors(reshape([1.e308,0.8e308,1.1e308,0.9e308],4,1),2)
  @test wide.mean ≈ .95e308
  @test wide.mcse ≈ .05e308
  # Moving day zero on the calendar cannot remove batch variation.
  for baseline in (-2.0^52,0.0,2.0^52)
    dates = reshape(baseline .+ (0:7),8,1)
    @test Pathogen._batch_errors(dates,2).mcse ≈ 2.
  end
  # Conditional and sampled estimators can be best for different questions.
  options = [[(error=.01, seconds=1.),(error=.1,seconds=.7)],
             [(error=.01, seconds=3.),(error=.01,seconds=.6)]]
  @test Pathogen._best_methods(options) == [1,2]
  shared = fill([(error=.01,seconds=.1),(error=.01,seconds=.3)],2)
  @test Pathogen._best_methods(shared,[([1,2],.25)]) == [1,1]
  @test Pathogen._best_methods(shared,[([1,2],.45)]) == [2,2]

  m = EpidemicModel(ILM,DiseaseGraph(:SIS),Population(DataFrame(id=1:2)),[:S,:I],(0.,1.),
                    (acquire=0.5,recover=0.5);changes=[0.2,0.8])
  fit = MCMC(m)
  rng = StableRNG(120)
  start!(rng,fit;history=History(m.graph,m.initial,m.window))
  q = InferenceQuestion(:ever,1;estimator=:draw)
  # Equal batch counts for a changing indicator do not establish precision.
  hits = reshape([1.,0.,0.,0.,1.,0.,0.,0.],8,1)
  dates = reshape(Union{Missing,Float64}[1.,missing,missing,missing,3.,missing,missing,missing],8,1)
  for (question,values) in ((q,hits),(InferenceQuestion(:date,1),dates))
    item = Pathogen._pilot_error(fit,question,:draw,values,2,1.)
    @test item.flag === :insufficient && isinf(item.error)
  end
  comparison = tune_sampler(rng,fit,q;warmup=0,sweeps=8,batches=2,
                            strategies=[:conditional,:forward],max_grid=2)
  @test comparison.skipped.strategy == [:conditional]
  @test comparison.skipped.path_attempts == [1]
  @test comparison.plan.strategy === :forward
  @test first(fit.markov_chains).iterations == 0
  @test_throws ArgumentError tune_sampler(rng,fit,q;strategies=[:conditional],max_grid=1)
  @test_throws ArgumentError iterate!(rng,fit,1,comparison.plan;moves=())
end

@testset "Select and freeze a one-pass schedule" begin
  pop = Population(DataFrame(id=1:3))
  constant = (p,pop,i) -> 1.0
  rf = RiskFunctions{SIR}((p,pop,i) -> p[1],constant,(p,pop,i,j) -> 1.0,constant,constant)
  priors = RiskPriors{SIR}(UnivariateDistribution[Uniform(0.1,1.)],
                           (UnivariateDistribution[] for _ in 1:4)...)
  obs = EventObservations{SIR}([-Inf,2.,3.],[6.,7.,8.])
  fit = MCMC(obs,EventExtents{SIR}(2.,2.),pop,[:I,:S,:S],rf,priors)
  rng = StableRNG(1333)
  start!(rng,fit;attempts=6,progress=false)
  q = InferenceQuestion(:date,2)
  result = tune_sampler(rng,fit,q,InferenceQuestion(:parameter,:ϵ₁);
                        warmup=8,sweeps=12,batches=3)
  @test result.plan.frozen
  @test first(result.plan.moves) isa Matrix
  @test Set(result.timing.strategy) == Set([:sir,:sir_dates,:course,:narrow,:wide])
  @test all(ismissing,result.timing.expected_unattempted_fraction)
  @test result.plan.path_attempts == 0
  @test_throws ArgumentError tune_sampler(rng,fit,q;path_attempts=(1,2))
  @test :linked in Pathogen._pilot_strategies(fit,(InferenceQuestion(:order,2,3),),nothing)
  @test isempty(result.skipped.reason)
  @test first(fit.markov_chains).iterations == 0
  @test isempty(first(fit.markov_chains).stats)
  @test_throws ArgumentError iterate!(rng,fit,4,result.plan;event_batches=0)
  iterate!(rng,fit,3,result.plan;progress=false)
  iterate!(rng,fit,3,result.plan;progress=false)
  @test first(fit.markov_chains).adapted_Σrp === nothing
  measured = question_draws!(rng,fit,4,result.plan;progress=false,save_every=1)
  @test isequal(measured,question_draws(fit,result.plan;burnin=7))
  @test all(d -> isapprox(d.score,replay(fit,d);atol=1e-9),first(fit.markov_chains).draws)
  @test all(isfinite,posterior_estimates(fit,result.plan).estimate)

  direct = sampling_plan(fit,q)
  @test Pathogen._plan_options(fit,direct,NamedTuple()).adapt_until == 0
  @test Pathogen._plan_options(fit,direct,(adapt_until=12,)).adapt_until == 12
  @test 0 < Pathogen._proposal_variance(Cauchy(0.,.4)) < Inf
  longtail = RiskPriors{SIR}(UnivariateDistribution[InverseGamma(1.5,1.)],
                             (UnivariateDistribution[] for _ in 1:4)...)
  other = MCMC(obs,EventExtents{SIR}(2.,2.),pop,[:I,:S,:S],rf,longtail)
  start!(rng,other;attempts=4,progress=false)
  trial = tune_sampler(rng,other,InferenceQuestion(:parameter,:ϵ₁);
                       strategies=[:course],warmup=0,sweeps=6,batches=2,event_batches=2)
  @test trial.plan.options.event_batches == 2
  @test isposdef(first(trial.plan.moves))
  iterate!(rng,other,1,trial.plan;progress=false)
  @test isfinite(sum(first(other.markov_chains).current.score))
end

@testset "A pilot can skip a complete rate table without losing the ordinary sampler" begin
  pop = Population(DataFrame(id=1:3))
  unit = (p,pop,i) -> 1.0
  # Case 2 is already infected before case 3 can be a source.
  # Only the SIR time update asks for that unused direction.
  pair = (p,pop,i,j) -> (i == 2 && j == 3 ? NaN : 1.0)
  rf = RiskFunctions{SIR}((p,pop,i) -> p[1],unit,pair,unit,unit)
  priors = RiskPriors{SIR}(UnivariateDistribution[Uniform(0.1,1.)],
                           (UnivariateDistribution[] for _ in 1:4)...)
  obs = EventObservations{SIR}([-Inf,2.,3.],[6.,7.,8.])
  fit = MCMC(obs,EventExtents{SIR}(0.5,0.5),pop,[:I,:S,:S],rf,priors)
  rng = StableRNG(3851)
  start!(rng,fit;attempts=4,progress=false)
  q = InferenceQuestion(:date,2)
  result = tune_sampler(rng,fit,q;strategies=(:sir,:course),warmup=1,sweeps=6,batches=2)
  @test result.skipped.strategy == [:sir]
  @test result.skipped.reason == [Pathogen._SIR_RATE_ERROR]
  @test result.plan.strategy === :course
  @test first(fit.markov_chains).iterations == 0
  iterate!(rng,fit,1,result.plan;progress=false)
  draw = first(fit.markov_chains).current
  @test isfinite(sum(draw.score)) && draw.score ≈ replay(fit,draw)
end

@testset "A date fixed by the observation model is a known constant" begin
  g,t = DiseaseGraph(:SIS), (0.,1.)
  model = EpidemicModel(ILM,g,Population(DataFrame(id=[1])),[:S],t,
                         (acquire=1.,recover=RateFormula(:gamma)))
  fit = MCMC(model;parameters=(gamma=.7,),priors=(gamma=Gamma(2.,.5),),
             constraints=[EventWindow(1,:acquire,.5)])
  rng = StableRNG(4321)
  h = History(g,model.initial,t,[Event(1,1,:acquire,.5)])
  start!(rng,fit;history=h)
  date, rate = InferenceQuestion(:date,1), InferenceQuestion(:parameter,:gamma)
  trial = tune_sampler(rng,fit,date,rate;warmup=3,sweeps=10,batches=2)
  @test trial.ranked
  @test trial.comparisons.trace == [:fixed,:varying]
  @test trial.comparisons.estimate[1] == 0.5

  @test Pathogen._known_constant(fit.problem,InferenceQuestion(:ever,1),:draw)
  @test !Pathogen._known_constant(fit.problem,InferenceQuestion(:episodes,1),:draw)

  # An identity callback is invariant but cannot estimate this rate.
  keep(rng,ll,x) = x
  stuck = tune_sampler(rng,fit,rate;risk_update=keep,warmup=2,sweeps=6,batches=2)
  @test !stuck.ranked
  @test stuck.comparisons.trace == [:flat]
  iterate!(rng,fit,2,stuck.plan)
  @test first(fit.markov_chains).current.parameters.gamma == 0.7
end

@testset "Pilot uses report bounds without conditioning on a current parent" begin
  pop = Population(DataFrame(id=1:2))
  unit(p,pop,i) = 1.0
  rf = RiskFunctions{SI}((p,pop,i) -> p[1],unit,(p,pop,i,j) -> 0.0,unit)
  empty = UnivariateDistribution[]
  priors = RiskPriors{SI}(UnivariateDistribution[Uniform(.75,1.25)],empty,empty,empty)
  obs = EventObservations{SI}(ILM,[2.,4.])
  fit = MCMC(obs,EventExtents{SI}(0.),pop,rf,priors)
  rng = StableRNG(96)
  start!(rng,fit;attempts=1,progress=false)
  date = InferenceQuestion(:date,1)
  order = InferenceQuestion(:order,1,2)
  rate = InferenceQuestion(:parameter,:ϵ₁)
  result = tune_sampler(rng,fit,date,order,rate;strategies=[:course],warmup=0,sweeps=32,batches=4)
  @test result.ranked
  @test result.comparisons.trace == [:fixed,:fixed,:varying]
  @test result.comparisons.estimate[1:2] == [2.,1.]
  bounded = MCMC(obs,EventExtents{SI}(1.),pop,rf,priors)
  @test Pathogen._known_constant(bounded.problem,order,:draw)
  @test !Pathogen._known_constant(bounded.problem,date,:draw)
  for kind in (:ever,:episodes,:infectious)
    @test !Pathogen._known_constant(bounded.problem,InferenceQuestion(kind,1;time=1.),:draw)
    @test Pathogen._known_constant(bounded.problem,InferenceQuestion(kind,1;time=2.),:draw)
  end
  latent = RiskFunctions{SEI}((p,pop,i) -> p[1],unit,(p,pop,i,j) -> 0.0,unit,unit)
  lp = RiskPriors{SEI}(UnivariateDistribution[Uniform(.75,1.25)],empty,empty,empty,empty)
  sei = MCMC(EventObservations{SEI}(ILM,[2.,4.]),EventExtents{SEI}(1.,0.),pop,latent,lp)
  @test Pathogen._question_scale(sei,date) == 1.
  @test_throws ArgumentError sampling_plan(sei,InferenceQuestion(:date,1;episode=2))
  @test !Pathogen._known_constant(sei.problem,date,:draw)
  @test Pathogen._known_constant(sei.problem,InferenceQuestion(:infectious,1;time=1.),:draw)
end

@testset "Tied removal reports keep the ordinary date pilots available" begin
  pop = Population(DataFrame(id=1:2))
  unit(p,pop,i) = 1.0
  rf = RiskFunctions{SIR}((p,pop,i) -> p[1],unit,(p,pop,i,j) -> 0.0,unit,unit)
  priors = RiskPriors{SIR}(UnivariateDistribution[Uniform(.75,1.25)],
                           (UnivariateDistribution[] for _ in 1:4)...)
  obs = EventObservations{SIR}(ILM,[2.,2.],[4.,4.])
  delayed = MCMC(obs,EventExtents{SIR}(1.,1.),pop,rf,priors)
  for (time,known) in ((2.,true),(3.,false),(3.5,false),(4.,true))
    status = InferenceQuestion(:infectious,1;time=time)
    @test Pathogen._known_constant(delayed.problem,status,:draw) == known
  end
  fit = MCMC(obs,EventExtents{SIR}(1.,0.),pop,rf,priors)
  q = InferenceQuestion(:order,1,2)
  @test_throws ArgumentError sampling_plan(fit,q;strategy=:paired)
  rng = StableRNG(96)
  start!(rng,fit;attempts=1,progress=false)
  pilot = tune_sampler(rng,fit,q;warmup=0,sweeps=8,batches=2)
  @test pilot.timing.strategy == [:course,:narrow,:wide]
  iterate!(rng,fit,2,pilot.plan;progress=false)
  @test all(d -> replay(fit,d) ≈ d.score, first(fit.markov_chains).draws)
end

@testset "Report incomplete roster coverage in short pilots" begin
  pop = Population(DataFrame(id=1:5))
  g, rng = DiseaseGraph(:SIS), StableRNG(230)
  states, window, rates = fill(:S,5), (0.,2.), (acquire=0.5,recover=0.5)
  fit = MCMC(EpidemicModel(ILM,g,pop,states,window,rates))
  start!(rng,fit;history=History(g,states,window))
  q = InferenceQuestion(:episodes,1)
  @test sampling_plan(fit,q).strategy === :forward
  result = tune_sampler(rng,fit,q;strategies=[:forward],warmup=0,sweeps=4,batches=2)
  @test result.timing.hidden_attempts_per_person == [4/5]
  @test result.timing.expected_unattempted_fraction[1] ≈ (1-1/5)^4
  @test any(s -> occursin("41%",s),result.plan.notes)
  for count in (0,-1,1.25,true,())
    @test_throws ArgumentError tune_sampler(rng,fit,q;path_attempts=count)
  end
  compare = tune_sampler(rng,fit,q;strategies=[:forward],path_attempts=(1,3,1),
                         warmup=0,sweeps=4,batches=2)
  @test compare.timing.path_attempts == [1,3]
  @test compare.timing.hidden_attempts_per_person == [4/5,12/5]
  @test compare.timing.expected_unattempted_fraction ≈ [(4/5)^4,(4/5)^12]
  @test compare.comparisons.path_attempts == compare.moves.path_attempts == [1,3]
  @test compare.moves.attempts == [4,12]
  @test compare.plan.path_attempts == compare.comparisons.path_attempts[compare.selected]
  @test_throws ArgumentError InferenceQuestion(:episodes,1,2)

  # The first-jump convention conditions on the set of events.
  legacy = MCMC(EpidemicModel(ILM,g,pop,states,window,rates;conditioning=:legacy))
  start!(rng,legacy;history=History(g,states,window,[Event(1,1,:acquire,1.)]))
  dates = tune_sampler(rng,legacy,InferenceQuestion(:date,1);warmup=0,sweeps=4,batches=2)
  @test_throws ArgumentError sampling_plan(legacy,q;path_attempts=2)
  @test dates.timing.strategy == [:dates]
  @test ismissing(dates.timing.expected_unattempted_fraction[1])
  @test all(==(1.0),dates.comparisons.occurrence)
end

@testset "Several path attempts before one rate update and one saved draw" begin
  g = DiseaseGraph(:SIS)
  m = EpidemicModel(TNILM,g,Population(DataFrame(id=1:2)),[:I,:S],(0.,1.),
                    (acquire=SourceRates(RateFormula(:a),[0. 1.; 1. 0.]),recover=.5))
  for style in (:forward,:conditional)
    fit = MCMC(m;parameters=(a=.4,),priors=(a=Gamma(2.,.25),))
    start!(StableRNG(313),fit,2;history=History(g,m.initial,m.window))
    q = InferenceQuestion(:episodes,2)
    trial = tune_sampler(StableRNG(414),fit,q;strategies=[style],path_attempts=3,
                         warmup=2,sweeps=4,batches=2)
    @test trial.plan.path_attempts == 3
    @test_throws ArgumentError iterate!(fit,1,trial.plan;path_attempts=7)
    @test sort(trial.moves.attempts) == [4,4,12,12]
    @test all(mc -> mc.iterations == 0 && isempty(mc.stats),fit.markov_chains)
    plan = sampling_plan(fit,q;strategy=style,path_attempts=3)
    @test length(plan.moves) == 2 && plan.path_attempts == 3
    # Reuse the covariance learned on the pilot copies in both runs.
    path, rate = trial.plan.moves
    manual = typeof(fit)(fit.problem,deepcopy(fit.markov_chains))
    iterate!(manual,5;moves=(path,path,path,rate))
    iterate!(fit,2,trial.plan;distributed=true)
    iterate!(fit,3,trial.plan)
    @test sort(move_diagnostics(fit).attempts) == [5,5,15,15]
    for (a,b) in zip(fit.markov_chains,manual.markov_chains)
      @test a.saved_sweeps == b.saved_sweeps == 0:5
      @test rand(deepcopy(a.chain_rng)) == rand(deepcopy(b.chain_rng))
      @test [d.history.events for d in a.draws] == [d.history.events for d in b.draws]
      @test [d.parameters for d in a.draws] == [d.parameters for d in b.draws]
      @test [d.sources for d in a.draws] == [d.sources for d in b.draws]
      @test all(d -> replay(fit,d) ≈ d.score, a.draws)
    end
  end
end

@testset "A reusable schedule specifies the number of random path attempts" begin
  model = ILM(Population(DataFrame(id=1:2)),DiseaseGraph(:SIS),(acquire=.5,recover=.5);
              initial=[:S,:S],window=(0.,1.))
  fit = MCMC(model)
  schedule = Schedule(ResamplePath(),ConditionalPath(2);path_attempts=3)
  @test occursin("× 3",sprint(show,schedule))
  @test sampling_plan(fit,schedule,EverInfected(1)).schedule === schedule
  @test_throws ArgumentError Schedule(ResamplePath();path_attempts=0)
  @test_throws ArgumentError Schedule(ConditionalPath(1);path_attempts=2)
  @test_throws ArgumentError sampling_plan(fit,Schedule(0.2))
  @test_throws ArgumentError sampling_plan(fit,Schedule(WithSources(LinkedShift())))
  @test_throws ArgumentError sampling_plan(fit,Schedule(ResampleSources()))
  start!(StableRNG(181),fit)
  iterate!(fit,2,schedule)
  @test sort(move_diagnostics(fit).attempts) == [2,6]
  paired = ILM(model.population,:SIS,(acquire=SourceRates(.1,ones(2,2)),recover=.5);
               initial=model.initial,window=model.window)
  other = MCMC(paired)
  start!(StableRNG(183),other)
  iterate!(other,2,Schedule(WithSources(ResamplePath());path_attempts=3))
  @test move_diagnostics(other).attempts == [6]
end
