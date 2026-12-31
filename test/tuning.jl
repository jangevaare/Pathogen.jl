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
  day = InfectionDate(1)
  who = InfectedBy(1,2)
  order = Before(1,2)
  values = reshape(collect(0.1:0.1:0.8),8,1)
  score(fit,q) = Pathogen._pilot_error(fit,q,q isa InfectedBy ? :conditional : :draw,
                                         values,2,1.)
  # No tests. The first acquisition occurs with probability less
  # than one, even though every draw supplied to the pilot has one.
  for q in (day,who,order)
    a = score(MCMC(m),q)
    @test a.flag === :insufficient && isinf(a.error)
    @test a.v.occurrence == 1 && ismissing(a.v.occurrence_mcse)
  end
  fixed = MCMC(m;fixed_paths=Dict(1=>[Event(1,:acquire,.5)]))
  @test score(fixed,day).flag === :varying
  @test score(fixed,order).flag === :insufficient
  second = EventWindow(1,:acquire,0.2,0.9;occurrence=2)
  bounded = MCMC(m;constraints=[second,EventWindow(2,:acquire,0.,1.)])
  @test score(bounded,order).flag === :varying
  @test score(bounded,who).v.occurrence_mcse == 0
  for specificity in (1.,0.999)
    fit = MCMC(m,VisitSchedule([(1,0.5)];specificity=specificity),[true])
    @test (score(fit,day).flag === :varying) == (specificity == 1.)
    @test score(fit,InfectionDate(1;episode=2)).flag === :insufficient
    @test !Pathogen._known_constant(fit.problem,EverInfected(1;time=.4),:draw)
    @test Pathogen._known_constant(fit.problem,EverInfected(1;time=.5),:draw) ==
          (specificity == 1.)
  end
  entry = EpidemicModel(ILM,g,m.population,[:I,:S],m.window,m.rates)
  present = MCMC(entry,VisitSchedule([(1,0.5)]),[true])
  @test score(present,day).flag === :insufficient
end

@testset "A custom count can have a known denominator without a known answer" begin
  m = ILM(Population(DataFrame(id=[1])),SI(1.);initial=[:S],window=(0.,1.))
  f = MCMC(m)
  rng = StableRNG(913)
  start!(rng,f;history=History(m,Event[]))
  start!(rng,f;history=History(m,[Event(1,:S=>:I,0.5)]))
  total = CustomQuestion("Acquisitions",d -> length(d.history);outcome=:count,always_defined=true)
  descriptive = CustomQuestion("Acquisitions",d -> length(d.history);conditioning="all histories")
  counts = reshape([0.,0.,1.,0.,1.,0.,1.,1.],8,1)
  score(q,x) = Pathogen._pilot_error(f,q,:draw,x,2,1.)
  @test score(total,counts).flag === :varying
  @test score(total,counts).v.occurrence_mcse == 0.
  @test score(total,zeros(8,1)).flag === :flat
  @test score(descriptive,counts).flag === :insufficient
  answer = posterior(f,total;burnin=0)
  @test answer.conditioning == "all histories"
  @test summary(answer).estimate == 0.5
  @test summary(answer).occurrence_mcse == 0.
  @test ismissing(summary(posterior(f,descriptive;burnin=0)).occurrence_mcse)
  for quantity in (:people,:episodes,:peak)
    @test summary(outbreak_distribution(f,quantity;burnin=0)).occurrence_mcse == 0.
  end
  @test summary(outbreak_distribution(f,:first_acquisition;burnin=0)).occurrence == 0.5
  bad = CustomQuestion("Missing onset",d -> missing;always_defined=true)
  @test_throws ArgumentError posterior(f,bad;burnin=0)
  partial = CustomQuestion("Missing onset",d -> missing)
  @test summary(posterior(f,partial;burnin=0)).occurrence == 0.
end

@testset "Warmup pilots have no access to production state" begin
  t = (0.,log(4.))
  m = EpidemicModel(ILM,DiseaseGraph(:SIS),Population(DataFrame(id=[1])),[:S],t,
                    (acquire=0.5,recover=0.5))
  fit = MCMC(m,VisitSchedule([(1,t[2])];sensitivity=.8,specificity=.9),[false])
  q = EverInfected(1)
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
  grouped = tune_sampler(StableRNG(10),fit,q,InfectiousAt(1);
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

@testset "A lone schedule keeps its initial covariance across continuation" begin
  m = EpidemicModel(ILM,DiseaseGraph(SI),Population(DataFrame(id=1:2)),[:S,:S],(0.,3.),
                    (infection=(p,pop,i,s,k)->p.rate,))
  rng = StableRNG(271)
  h = History(m.graph,m.initial,m.window,[Event(1,1,:infection,2.)])
  fit = MCMC(m;parameters=(rate=0.4,),priors=(rate=Gamma(2.,0.2),),fixed_paths=h)
  start!(rng,fit,2;history=h)
  q = ParameterValue(:rate)
  pilot = tune_sampler(rng,fit,q;warmup=12,sweeps=16,batches=4)
  plan = pilot.plan
  @test plan.path_attempts == 0
  @test_throws ArgumentError sampling_plan(fit,q;path_attempts=2)
  @test !pilot.ranked && pilot.assessed
  @test first(plan.moves).covariance === :prior
  @test !plan.frozen
  @test isempty(first(fit.markov_chains).tuning)
  @test_throws ArgumentError tune_sampler(rng,fit,q;sweeps=3,batches=3)
  @test_throws ArgumentError tune_sampler(rng,fit;warmup=8,sweeps=8,batches=4)
  not_seen = InfectionDate(2)
  inconclusive = tune_sampler(rng,fit,not_seen;warmup=2,sweeps=6,batches=3)
  @test !inconclusive.ranked
  @test inconclusive.comparisons.trace == [:absent]
  continuous = typeof(fit)(fit.problem,deepcopy(fit.markov_chains))
  iterate!(rng,continuous,9,plan)
  iterate!(rng,fit,3,plan)
  iterate!(rng,fit,6,plan)
  for (a,b) in zip(fit.markov_chains,continuous.markov_chains)
    @test a.current.parameters == b.current.parameters
    @test a.tuning[1].covariance == b.tuning[1].covariance == a.tuning[1].initial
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
  @test Pathogen._best_methods(shared,[([1,2],.25,0.)]) == [1,1]
  @test Pathogen._best_methods(shared,[([1,2],.45,0.)]) == [2,2]
  @test Pathogen._best_methods(shared,[([1,2],.45,.1)]) == [1,1]

  m = EpidemicModel(ILM,DiseaseGraph(:SIS),Population(DataFrame(id=1:2)),[:S,:I],(0.,1.),
                    (acquire=0.5,recover=0.5);changes=[0.2,0.8])
  fit = MCMC(m)
  rng = StableRNG(120)
  start!(rng,fit;history=History(m.graph,m.initial,m.window))
  q = EverInfected(1;estimator=:draw)
  # Equal batch counts for a changing indicator do not establish precision.
  hits = reshape([1.,0.,0.,0.,1.,0.,0.,0.],8,1)
  dates = reshape(Union{Missing,Float64}[1.,missing,missing,missing,3.,missing,missing,missing],8,1)
  for (question,values) in ((q,hits),(InfectionDate(1),dates))
    item = Pathogen._pilot_error(fit,question,:draw,values,2,1.)
    @test item.flag === :insufficient && isinf(item.error)
  end
  comparison = tune_sampler(rng,fit,q;warmup=0,sweeps=8,batches=2,
                            strategies=[:conditional,:forward],max_grid=2)
  @test comparison.skipped.strategy == [:conditional]
  @test comparison.skipped.path_attempts == [1]
  @test ismissing(only(comparison.skipped.schedule_id))
  @test ismissing(only(comparison.skipped.rate_passes))
  @test comparison.timing.schedule_id == [1]
  @test comparison.timing.rate_passes == [0]
  @test comparison.plan.strategy === :forward
  @test first(fit.markov_chains).iterations == 0
  @test_throws ArgumentError tune_sampler(rng,fit,q;strategies=[:conditional],max_grid=1)
  @test_throws ArgumentError iterate!(rng,fit,1,comparison.plan;moves=())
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
  date, rate = InfectionDate(1), ParameterValue(:gamma)
  trial = tune_sampler(rng,fit,date,rate;warmup=3,sweeps=10,batches=2)
  @test trial.assessed && !trial.ranked
  @test trial.comparisons.trace == [:fixed,:varying]
  @test trial.comparisons.estimate[1] == 0.5

  @test Pathogen._known_constant(fit.problem,EverInfected(1),:draw)
  @test !Pathogen._known_constant(fit.problem,EpisodeCount(1),:draw)

  # An identity callback is invariant but cannot estimate this rate.
  keep(rng,ll,x) = x
  stuck = tune_sampler(rng,fit,rate;risk_update=keep,warmup=2,sweeps=6,batches=2)
  @test !stuck.ranked
  @test stuck.comparisons.trace == [:flat]
  iterate!(rng,fit,2,stuck.plan)
  @test first(fit.markov_chains).current.parameters.gamma == 0.7
end

@testset "Shuffled path attempts visit the hidden roster" begin
  # Each pass starts afresh, even halfway through a sweep.
  rng = StableRNG(174)
  roster = [8,3,9,12,1]
  order = similar(roster)
  counts = zeros(Int,5,5)
  valid = true
  for _ in 1:2000
    selected = [Pathogen._next_person!(rng,order,roster,j) for j in 1:13]
    valid &= allunique(selected[1:5]) && allunique(selected[6:10]) &&
             allunique(selected[11:13]) && all(in(roster),selected)
    for j in 1:5
      counts[j,findfirst(==(selected[j]),roster)] += 1
    end
  end
  @test valid && roster == [8,3,9,12,1]
  @test all(x -> 300 <= x <= 500,counts)
  @test Pathogen._untouched(5,0,6) == 1.
  @test Pathogen._untouched(5,7,3) ≈ (2/5)^7
  @test Pathogen._untouched(5,1,5) == Pathogen._untouched(5,2,6) == 0.
end

@testset "A shuffled schedule agrees with targeted conditional moves" begin
  m = ILM(Population(DataFrame(id=1:5)),:SIS,(acquire=SourceRates(.3,fill(.1,5,5)),recover=.5);
          initial=fill(:S,5),window=(0.,2.))
  for wrap in (identity,WithSources)
    fit = MCMC(m;fixed_paths=Dict(2=>Event[],4=>Event[]))
    start!(StableRNG(521),fit;history=History(m))
    step = Schedule(wrap(ConditionalPath()),ConditionalPath(3);path_attempts=5)
    state = only(fit.markov_chains).current
    work = LikelihoodWorkspace(m)
    rng = StableRNG(522)
    reference = copy(rng)
    for _ in 1:3
      # Select three, then two from a fresh list. The targeted move at
      # the end is independent of the attempt count.
      for visits in (3,2)
        available = [1,3,5]
        for j in 1:visits
          k = rand(reference,j:3)
          person = available[k]
          available[k] = available[j]
          state = apply_move(reference,wrap(ConditionalPath(person)),fit.problem,state,work)
        end
      end
      state = apply_move(reference,ConditionalPath(3),fit.problem,state,work)
      iterate!(rng,fit,1,step)
      actual = only(fit.markov_chains).current
      @test actual.history.events == state.history.events
      @test actual.score ≈ state.score
      @test rand(copy(rng)) == rand(copy(reference))
    end
    @test sort(move_diagnostics(fit).attempts) == [3,15]
  end
end

@testset "Report incomplete roster coverage in short pilots" begin
  pop = Population(DataFrame(id=1:5))
  g, rng = DiseaseGraph(:SIS), StableRNG(230)
  states, window, rates = fill(:S,5), (0.,2.), (acquire=0.5,recover=0.5)
  fit = MCMC(EpidemicModel(ILM,g,pop,states,window,rates))
  start!(rng,fit;history=History(g,states,window))
  q = EpisodeCount(1)
  @test sampling_plan(fit,q).strategy === :forward
  result = tune_sampler(rng,fit,q;strategies=[:forward],path_attempts=1,warmup=0,sweeps=4,batches=2)
  @test result.timing.hidden_attempts_per_person == [4/5]
  @test result.timing.expected_unattempted_fraction[1] ≈ (1-1/5)^4
  @test any(s -> occursin("41%",s),result.plan.notes)
  @test result.plan.path_attempts == 1
  @test any(s -> occursin("20%",s) && occursin("one attempt",s),result.plan.notes)
  # If the default was not tried, an inconclusive pilot returns the
  # first compatible choice. Its notes must describe the same schedule.
  flat = CustomQuestion("Constant",d -> 1.;always_defined=true)
  fallback = tune_sampler(StableRNG(231),fit,flat;strategies=[:forward],path_attempts=(1,2),
                          warmup=0,sweeps=4,batches=2)
  @test fallback.plan.assessment.status === :inconclusive
  @test fallback.plan.path_attempts == 1
  @test any(s -> occursin("first compatible schedule",s),fallback.plan.notes)
  @test any(s -> occursin("20%",s),fallback.plan.notes)
  @test any(s -> occursin("41%",s),fallback.plan.notes)
  for count in (0,-1,1.25,true,())
    @test_throws ArgumentError tune_sampler(rng,fit,q;path_attempts=count)
  end
  compare = tune_sampler(rng,fit,q;strategies=[:forward],path_attempts=(1,3,1),
                         warmup=0,sweeps=4,batches=2)
  @test compare.timing.path_attempts == [1,3]
  @test compare.timing.hidden_attempts_per_person == [4/5,12/5]
  @test compare.timing.expected_unattempted_fraction ≈ [(4/5)^4,(2/5)^4]
  @test compare.comparisons.path_attempts == compare.moves.path_attempts == [1,3]
  @test compare.moves.attempts == [4,12]
  @test compare.plan.path_attempts == (compare.ranked ?
    compare.comparisons.path_attempts[compare.selected] : recommend(fit,q).path_attempts)
  @test_throws MethodError EpisodeCount(1,2)

  # Count both random steps. The targeted step has its own diagnostic.
  schedule = Schedule(ResamplePath(),ConditionalPath(),ConditionalPath(1);path_attempts=3)
  manual = recommend(rng,fit,q;schedule,pilot=(refine=0,warmup=0,sweeps=4,batches=2))
  stats = manual.assessment.sampler
  @test sort(stats.moves.attempts) == [4,12,12]
  @test only(stats.timing.hidden_attempts_per_person) == 24/5
  @test only(stats.timing.expected_unattempted_fraction) ≈ (2/5)^8
  @test count(s -> occursin("random path move",s),manual.notes) == 1
  @test any(s -> occursin("3 attempts",s) && occursin("84%",s),manual.notes)

  # The first-jump convention conditions on the set of events.
  roster = History(g,states,window,[Event(1,1,:acquire,1.)])
  legacy = MCMC(EpidemicModel(ILM,g,pop,states,window,rates;conditioning=:first_event);
                event_roster=roster)
  start!(rng,legacy;history=roster)
  dates = tune_sampler(rng,legacy,InfectionDate(1);warmup=0,sweeps=4,batches=2)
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
    q = EpisodeCount(2)
    trial = tune_sampler(StableRNG(414),fit,q;strategies=[style],path_attempts=3,
                         warmup=2,sweeps=4,batches=2)
    @test trial.plan.path_attempts == 3
    @test_throws ArgumentError iterate!(fit,1,trial.plan;path_attempts=7)
    @test sort(trial.moves.attempts) == [4,4,12,12]
    @test all(mc -> mc.iterations == 0 && isempty(mc.stats),fit.markov_chains)
    plan = sampling_plan(fit,q;strategy=style,path_attempts=3)
    @test length(plan.moves) == 2 && plan.path_attempts == 3
    # A fresh shuffle starts at the same point on every worker after a pause.
    uninterrupted = deepcopy(fit)
    iterate!(uninterrupted,5,trial.plan)
    iterate!(fit,2,trial.plan;distributed=true)
    iterate!(fit,3,trial.plan)
    @test sort(move_diagnostics(fit).attempts) == [5,5,15,15]
    for (a,b) in zip(fit.markov_chains,uninterrupted.markov_chains)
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

@testset "Charge once for each method used to answer questions about one child" begin
  people = Population(DataFrame(id=1:3))
  model = TNILM(people, SI(SourceRates(1.,ones(3,3))); initial=[:I,:I,:S], window=(0.,2.))
  fit = MCMC(model;constraints=CaseReports([nothing,nothing,1.]))
  start!(MersenneTwister(19),fit)
  plan = sampling_plan(fit, InfectedBy(3,1), InfectedBy(3,2))
  a = Pathogen._pilot_trace(fit,plan,plan.estimators,4)
  b = Pathogen._pilot_trace(fit,plan,[:draw,:draw],4)
  # The recorded parents vary only for the second question and the
  # conditional probability varies only for the first. A mixed estimate
  # needs both computations, whichever question was timed first.
  a.values[:,1,:] .= [.1 .2; .1 .2; .3 .2; .3 .2]
  b.values[:,1,:] .= [0. 0.; 0. 0.; 0. 1.; 0. 1.]
  a.cost[1], b.cost[1] = 200_000_000, 300_000_000
  trial = (traces=[a,b],seconds=1.)
  choices = Pathogen._estimator_choices(fit,plan,trial,2)
  times = Dict(Tuple(x.method for x in bundle) => sum(x.seconds for x in bundle)
               for bundle in choices)
  @test times[(:conditional,:conditional)] ≈ 1.2
  @test times[(:draw,:draw)] ≈ 1.3
  @test times[(:conditional,:draw)] ≈ 1.5

  # If a request always uses the recorded parent, reading it once
  # already answers every other sampled question about this child.
  explicit = sampling_plan(fit,InfectedBy(3,1;estimator=:draw),InfectedBy(3,2))
  a.methods = explicit.estimators
  a.values[:,1,1] .= b.values[:,1,1]
  a.cost .= [300_000_000,200_000_000]
  b.cost .= [0,300_000_000]
  paired = Pathogen._estimator_choices(fit,explicit,trial,2)
  @test [sum(x.seconds for x in bundle) for bundle in paired] ≈ [1.5,1.3]

  # A pilot may integrate introductions, use both methods for one
  # child and have an explicit request for a recorded source. The
  # explicit request already paid for reading that source.
  combined = sampling_plan(fit,IntroductionCount(),InfectedBy(3,1),
                           InfectedBy(3,2),InfectedBy(3,0;estimator=:draw))
  cursor = Pathogen._pilot_cursor(MersenneTwister(172),fit,combined,(sweeps=4,warmup=0))
  a,b = cursor.traces
  a.values[:,1,:] .= [.1 .1 .2 1.; .1 .1 .2 1.; .3 .3 .2 0.; .3 .3 .2 0.]
  b.values[:,1,1:3] .= [0. 0. 0.; 0. 0. 0.; 0. 0. 1.; 0. 0. 1.]
  a.cost .= [400_000_000,200_000_000,0,300_000_000]
  b.cost .= [20_000_000,300_000_000,0,0]
  bundles = Pathogen._estimator_choices(fit,combined,(;traces=cursor.traces,seconds=1.),2)
  winner = only(filter(row -> all(x -> isfinite(x.error),row),bundles))
  @test [x.method for x in winner] == [:conditional,:conditional,:draw,:draw]
  @test sum(x.seconds for x in winner) ≈ 1.9

  # The conditional pass is charged once, even when its first
  # question switches to a sampled answer in the mixed choice.
  counts = sampling_plan(fit,IntroductionCount(),ReproductionNumber())
  cursor = Pathogen._pilot_cursor(MersenneTwister(173),fit,counts,(sweeps=4,warmup=0))
  a,b = cursor.traces
  a.values[:,1,:] .= [.1 .1; .1 .1; .1 .3; .1 .3]
  b.values[:,1,:] .= [0. 0.; 0. 0.; 1. 0.; 1. 0.]
  a.cost .= [400_000_000,0]
  b.cost .= [20_000_000,40_000_000]
  bundles = Pathogen._estimator_choices(fit,counts,(;traces=cursor.traces,seconds=1.),2)
  @test [sum(x.seconds for x in bundle) for bundle in bundles] ≈ [1.4,1.06,1.42]
  @test [x.method for x in last(bundles)] == [:draw,:conditional]
end
