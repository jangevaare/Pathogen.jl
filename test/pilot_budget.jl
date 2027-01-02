using Serialization

@testset "A planning deadline applies to the analysis as a whole" begin
  people = Population(DataFrame(name=["A"]))
  final_visit = log(4.0)
  tests = VisitSchedule([(1,final_visit)]; sensitivity=0.8,specificity=0.9)
  model = ILM(people,SIS(0.5,0.5); initial=[:S],window=(0.,final_visit),observations=tests)
  records = HistoryObservations(model,[false])
  problem = InferenceProblem(records)
  questions = (EverInfected(1),InfectiousAt(1,final_visit))
  rng = MersenneTwister(501)
  before = copy(rng)
  rules = recommend(rng,problem,questions...;chains=2)
  @test rules.assessment.status === :static
  @test rules.starts === nothing
  @test rand(copy(rng)) == rand(copy(before))
  for settings in ((seconds=0.,), (seconds=Inf,), (seconds=NaN,), (refine=-1,), (warmup=true,),
                   (sweeps=8,batches=5), (scales=(0.,1.),), (tempering=(sweeps=16,),),
                   (warmup=8,sampler=(warmup=9,)))
    @test_throws ArgumentError recommend(rng,problem,questions...;pilot=settings)
  end
  @test rand(copy(rng)) == rand(copy(before))

  # This deterministic clock runs out during validation. No state could
  # have been tried, so the exception should describe both pending chains.
  tick = Ref(0.)
  clock() = (tick[] += 1.)
  exhausted = try
    recommend(rng,problem,questions...;chains=2,pilot=(seconds=0.1,),_clock=clock)
  catch error
    error
  end
  @test exhausted isa StartExhausted
  @test exhausted.attempts == [0,0]
  @test exhausted.elapsed > 0

  ready = recommend(rng,problem,questions...;chains=2,pilot=(refine=1,sweeps=0))
  @test ready.assessment.status === :starts_only
  @test ready.assessment.starts.refined == [1,1]

  # Supplying complete starts should not bypass the integer check for chains.
  for (chains,starts) in ((true,ready.starts[1:1]),(2.0,ready.starts))
    @test_throws ArgumentError recommend(rng,problem,questions...;starts,chains,pilot=(sweeps=0,))
  end

  # Allow one clock check per supplied start. The budget expires before
  # the first candidate runs, so only the eligible schedules can guide us.
  function after_starts(strategies)
    now = Ref(0)
    recommend(MersenneTwister(56),problem,questions...;starts=ready.starts,
              pilot=(seconds=length(ready.starts)+1, sampler=(;strategies)),
              _clock=() -> (now[] += 1))
  end
  @test rules.strategy === :conditional
  limited = after_starts((:forward,))
  @test limited.assessment.status === :inconclusive
  @test limited.assessment.sampler === nothing
  @test limited.assessment.rounds == 0
  @test limited.strategy === :forward
  @test first(limited.moves) isa ResamplePath
  @test any(s -> occursin("first compatible schedule",s),limited.notes)
  included = after_starts((:forward,:conditional))
  @test included.strategy === rules.strategy
  @test included.estimators == rules.estimators
  @test any(s -> occursin("original schedule",s),included.notes)

  # Replaying on every refinement or just the final pass must give the
  # same starts when the deadline permits all of the requested work.
  function refined(settings)
    recommend(MersenneTwister(57),problem,questions...;chains=2,
              pilot=merge((refine=3,sweeps=0),settings),_clock=() -> 0.)
  end
  checked, ordinary = refined((seconds=1.,)), refined((;))
  @test checked.assessment.starts.refined == ordinary.assessment.starts.refined == [3,3]
  for (a,b) in zip(checked.starts,ordinary.starts)
    @test a.history.events == b.history.events
    @test isfinite(logtarget(problem,b))
    @test a.parameters == b.parameters && a.transmissions == b.transmissions
  end
  @test all(state -> isfinite(logtarget(problem,state)),ready.starts)
  @test_throws ArgumentError infer(rng,problem,ready;chains=1)
  @test_throws ArgumentError infer(rng,InferenceProblem(records),ready)
  @test_throws ArgumentError infer(rng,problem,ready;questions=questions)
  @test_throws ArgumentError infer(rng,problem,ready;history=first(ready.starts).history)
  # A copied plan can be reused after a checkpoint. Its random stream,
  # saved rows and diagnostics all belong to the new production run.
  fit = infer(MersenneTwister(502),problem,deepcopy(ready);warmup=2,sweeps=3)
  @test posterior_estimates(fit).estimate ≈ [5/17,2/17]
  target = target_draws(fit)
  @test target.sweep == [3,4,5,3,4,5]
  @test target.posterior ≈ target.epidemic + target.observation + target.source + target.prior + target.genetic
  @test target_draws(fit;thin=2).sweep == [3,5,3,5]
  for (chain,state) in zip(fit.markov_chains,ready.starts)
    @test chain.saved_sweeps == [0,3,4,5]
    @test first(chain.draws).history.events == state.history.events
    @test first(chain.draws).history.events !== state.history.events
    @test all(stats -> stats.attempts == 5,values(chain.stats))
  end

  # Simulate a single slow callback in the second chain. This incomplete
  # round may use time, but can never contribute a row to the comparison.
  elapsed = Ref(0.)
  function expensive_second_chain(strategy,chain,steps,warmup)
    elapsed[] += 2.
    return 2.
  end
  short = recommend(rng,problem,questions...;starts=ready.starts,
    pilot=(seconds=1.,warmup=0,sweeps=4,batches=2),_clock=() -> elapsed[],
    _cost=expensive_second_chain)
  @test short.assessment.status === :inconclusive
  @test short.assessment.rounds == 0
  @test short.assessment.overrun == 1.
  @test sum(short.assessment.sampler.effort.measured) == 1
  @test all(iszero,short.assessment.sampler.effort.included)
  @test all(isempty,short.assessment.sampler.traces.values)
  @test short.assessment.starts.refined == [0,0]
  @test short.strategy === rules.strategy
  @test short.estimators == rules.estimators
  @test first(short.starts).history.events == first(ready.starts).history.events

  measured = recommend(rng,problem,questions...;starts=ready.starts,
    pilot=(warmup=3,sweeps=6,batches=2,scales=(1.,1.)))
  @test measured.assessment.status === :ranked
  @test measured.assessment.rounds == 6
  @test measured.assessment.sampler.warmup == 3
  report = measured.assessment.sampler
  @test all(==(3),report.effort.warmup)
  @test all(==(6),report.effort.measured)
  @test report.effort.measured == report.effort.included
  @test all(trace -> size(trace) == (6,2),report.traces.values)
  @test all(x -> x ≈ 5/17,first(report.traces.values))
  @test length(measured.assessment.sampler.seeds) == 2
  @test all(==(6),measured.assessment.sampler.moves.attempts)
  @test measured.assessment.sampler.comparisons.estimate[1:2] ≈ [5/17,2/17]
  @test posterior_estimates(infer(rng,problem,measured;warmup=0,sweeps=3)).estimate ≈ [5/17,2/17]
end

@testset "Optional pilot settings are checked before drawing a single start" begin
  people = Population(DataFrame(name=["A"]))
  process = SI(SourceRates(0.5, zeros(1,1)))
  network = TNILM(people, process; initial=[:I], window=(0.,1.))
  sample = SequenceSample(1, 1, 0.5, Pathogen.RNASeq("A"))
  genetic = PhyloILM(people, process; initial=[:I], window=(0.,1.),
                     genetics=GeneticData(Pathogen.JC69(0.1), [sample]))
  rng = MersenneTwister(860)
  before = copy(rng)
  for setting in ((clock=123,), (clock=nothing, people=[1]), (people=[1],),
                  (threshold="low",), (min_correlation=NaN,))
    @test_throws ArgumentError recommend(rng, network; pilot=(transmission=setting,))
  end
  @test_throws ArgumentError recommend(rng, network; pilot=(threaded=1,))
  @test_throws ArgumentError recommend(rng, genetic; pilot=(tempering=(distributed=1,),))
  @test rand(copy(rng), UInt64, 4) == rand(before, UInt64, 4)
end

@testset "The adaptation and measurement clocks survive arbitrary chunks" begin
  people = Population(DataFrame(id=[1]))
  model = ILM(people,SIS(0.5,0.5);initial=[:S],window=(0.,2.))
  problem = InferenceProblem(model;priors=(frequency=Beta(2,3),),fixed_paths=Dict(1 => Event[]))
  fit = MCMC(problem)
  start!(MersenneTwister(944),fit)
  plan = recommend(fit,ParameterValue(:frequency))
  whole = deepcopy(only(fit.markov_chains))
  pieces = deepcopy(whole)
  Pathogen._pilot_sweep!(pieces.chain_rng,pieces,problem,2,plan,plan.moves,true,nothing;horizon=11)
  # Stop in the middle of warmup. Reading the saved chain must preserve
  # both the running covariance and the next draw from its random stream.
  pieces = mktemp() do _, checkpoint
    serialize(checkpoint, pieces)
    seekstart(checkpoint)
    deserialize(checkpoint)
  end
  for (chain,counts) in ((whole,(11,)),(pieces,(5,1,3)))
    for count in counts
      Pathogen._pilot_sweep!(chain.chain_rng,chain,problem,count,plan,plan.moves,true,nothing;horizon=11)
    end
  end
  @test pieces.current.parameters == whole.current.parameters
  @test pieces.tuning[1].moments.n == 11
  @test pieces.tuning[1].covariance == whole.tuning[1].covariance
  @test rand(copy(pieces.chain_rng)) == rand(copy(whole.chain_rng))
  moments = deepcopy(pieces.tuning[1].moments)
  partial = Pathogen._pilot_trace(fit,plan,plan.estimators,7)
  reference = Pathogen._pilot_trace(fit,plan,plan.estimators,7)
  for (chain,trace,counts) in ((whole,reference,(7,)),(pieces,partial,(1,3,3)))
    monitor = Pathogen._pilot_monitor([trace],1)
    for count in counts
      Pathogen._pilot_sweep!(chain.chain_rng,chain,problem,count,plan,plan.moves,false,monitor)
    end
  end
  @test partial.values == reference.values
  @test pieces.tuning[1].moments.n == moments.n
  @test pieces.tuning[1].moments.scatter == moments.scatter

  # A grid overflow part way through a later round excludes the whole
  # schedule. Report costs and estimates for the same complete prefix.
  cursor = Pathogen._pilot_cursor(MersenneTwister(109),fit,plan,(sweeps=3,warmup=0))
  budget = Pathogen._PilotBudget(() -> 0.,0.,Inf)
  run_round(n) = Pathogen._balanced_round!([cursor],problem,budget,n,1,false,nothing)
  @test run_round(1)
  trace = only(cursor.traces)
  saved = copy(trace.cost)
  cursor.monitors[1] = function (draw)
    trace.cost[1] += 1000
    throw(ArgumentError(Pathogen._GRID_CAPACITY))
  end
  @test run_round(2)
  @test cursor.exclusion == Pathogen._GRID_CAPACITY
  @test cursor.measured == 1
  @test trace.cost == saved
  # A later schedule keeps its original index even when the first
  # was dropped. Its own stream and complete prefix remain intact.
  later = Pathogen._pilot_cursor(MersenneTwister(110),fit,plan,(sweeps=3,warmup=0))
  chain = copy(later.seeds)
  @test Pathogen._balanced_round!([cursor,later],problem,budget,1,3,false,nothing)
  records = Pathogen._pilot_records([cursor,later])
  @test records.traces.schedule_id == records.effort.schedule_id == [1,2]
  @test records.effort.included == [1,3]
  @test records.traces.seconds[1] == only(saved) / 1e9
  @test size.(records.traces.values) == [(1,1),(3,1)]
  @test [cursor.seeds,later.seeds][last(records.traces.schedule_id)] == chain
  @test Pathogen._measured_trial(later,2).schedule_id == 2
end


@testset "A precise average cannot hide incompatible pilot chains" begin
  people = Population(DataFrame(id=[1]))
  model = ILM(people,SIS(0.4,0.5);initial=[:S],window=(0.,12.))
  fit = MCMC(model;constraints=[EventWindow(1,:S => :I,0.,12.)])
  early = collect(0.05:0.05:1.6)
  dates = hcat(early,early .+ 9.0)
  answer = Pathogen._pilot_error(fit,InfectionDate(1),:draw,dates,4,1.)
  @test answer.flag === :conflict
  @test isinf(answer.error)
  @test !Pathogen._pilot_chain_conflict([early early],4)
  @test Pathogen._pilot_chain_conflict([zeros(32) ones(32)],4)
  # The chains give similar answers when an episode is present. They
  # disagree on how frequently it is present.
  frequent = Union{Missing,Float64}[i % 11 == 0 ? missing : i % 3 for i in 1:64]
  rare = Union{Missing,Float64}[i % 11 == 0 ? i % 3 : missing for i in 1:64]
  @test Pathogen._pilot_chain_conflict([frequent rare],4)
end

@testset "Diversify only generated starts, within the same attempt limit" begin
  people = Population(DataFrame(id=[1]))
  model = ILM(people,SIS(0.7,0.5); initial=[:S], window=(0.,4.))
  problem = InferenceProblem(model; constraints=[EventWindow(1,:S => :I,1.,3.)])
  function prepare(;options...)
    recommend(MersenneTwister(94),problem,InfectionDate(1);chains=3,
              pilot=(refine=0,sweeps=0,options...))
  end
  original = prepare(alternatives=0)
  varied = prepare(alternatives=3)
  starts = varied.assessment.starts
  @test starts.alternatives[1] == 0
  @test all(starts.attempts + starts.alternatives .<= varied.assessment.limits.attempts)
  @test all(iszero,original.assessment.starts.alternatives)
  @test first(original.starts).history.events == first(varied.starts).history.events
  @test all(state -> isfinite(logtarget(problem,state)),varied.starts)
  @test_throws ArgumentError prepare(alternatives=-1)
  @test_throws ArgumentError prepare(alternatives=true)

  # Two chains may use different editing IDs. Their nearly identical
  # dates are still a useful warning and never license changing a supplied
  # starting state.
  first_history = History(model,[Event(42,1,:S => :I,2.)])
  second_history = History(model,[Event(3,1,:S => :I,nextfloat(2.))])
  supplied = [EpidemicState(first_history),EpidemicState(second_history)]
  checked = recommend(MersenneTwister(14),problem;starts=supplied,
                      pilot=(sweeps=0,alternatives=2))
  @test checked.assessment.starts.duplicates == [(2,1)]
  @test checked.assessment.starts.alternatives == [0,0]
  @test last(checked.starts).history.events == second_history.events
  fixed = InferenceProblem(model;fixed_paths=first_history)
  @test_throws ArgumentError recommend(MersenneTwister(15),fixed;starts=supplied,pilot=(sweeps=0,))
end
@testset "Assessing one schedule cannot establish a winner" begin
  model = ILM(Population(DataFrame(id=[1])), SI(0.4); initial=[:S], window=(0.,1.))
  problem = InferenceProblem(model; priors=(rate=Beta(2,3),), fixed_paths=Dict(1=>Event[]))
  q = ParameterValue(:rate)
  pilot = (refine=0,warmup=4,sweeps=32,batches=4,threaded=true)
  fit = MCMC(problem)
  result = recommend(MersenneTwister(44),problem,q; chains=1,pilot=pilot)
  @test result.assessment.status === :assessed
  @test !result.frozen
  @test !result.assessment.sampler.ranked
  @test !result.assessment.sampler.threaded
  for options in ((attempts=0,), (intializer=:auto,))
    @test_throws ArgumentError recommend(problem,q; initialization=options,pilot=(sweeps=0,))
    @test_throws ArgumentError infer(problem; initialization=options,sweeps=1)
    @test_throws ArgumentError start!(fit; options...)
  end
  @test recommend(problem,q; initialization=(initializer=:auto,),pilot=(sweeps=0,)).starts !== nothing
  @test infer(problem; initialization=(initializer=:auto,),sweeps=1) isa MCMC
  @test start!(fit; initializer=:auto) isa MCMC
end

@testset "Distinct date schedules on a known roster" begin
  for (i,course) in enumerate((SI(0.4), SEIR(0.4,0.8,0.5)))
    model = ILM(Population(DataFrame(id=1:5)), course; initial=fill(:S,5), window=(0.,15.))
    records = i == 1 ? CaseReports(4.:8.;delay=(0.,2.)) :
      CaseReports(4.:8.;delay=(0.,2.),latency=(1.,1.),removals=9.:13.)
    problem = InferenceProblem(model;constraints=records)
    plan = recommend(MersenneTwister(185),problem,InfectionDate(1);chains=2,
                     pilot=(refine=0,warmup=1,sweeps=8,batches=2))
    report = plan.assessment.sampler
    @test report.timing.strategy == [:dates, :date_batch, :date_pass]
    @test report.timing.date_groups == [5,5,5]
    @test report.timing.dates_per_sweep == [1,3,5]
    @test report.timing.date_attempts == [16,48,80]
    @test report.timing.expected_untouched_dates ≈ [0.8^8,0.4^8,0.]
    @test report.timing.untouched_dates[end] == 0
    @test all(x -> 0 <= x <= 1,report.timing.untouched_dates)
    @test all(report.timing.date_changes .<= report.timing.date_attempts)
    @test all(>(0),report.timing.trace_bytes)
    @test length(unique(collect(Iterators.flatten(report.seeds)))) == 6
    @test report.ranked == (report.schedule_comparisons > 0)
    # Production keeps the plan and respects the original evidence.
    fit = infer(MersenneTwister(186),problem,plan;warmup=2,sweeps=4)
    @test fit.plan === plan
    @test all(c -> all(d -> isfinite(logtarget(problem,d.state)), c.draws),fit.markov_chains)
    if i == 2
      for chain in fit.markov_chains, draw in chain.draws, person in 1:5
        exposure,onset,removal = events_for(draw.history,person)
        @test removal.time == person+8
        @test onset.time ≈ exposure.time+1
      end
    end
  end
end

@testset "A temporary network counts date proposals separately from move calls" begin
  people = Population(DataFrame(id=1:5))
  model = ILM(people,SI(SourceRates(.4,fill(.1,5,5)));initial=fill(:S,5),window=(0.,12.))
  problem = InferenceProblem(model;constraints=CaseReports(4.:8.;delay=(0.,2.)))
  for (scan,n) in ((:batch,3),(:pass,5))
    schedule = Schedule(ShiftEventTime(0.3),WithSources(ShiftEventTime(0.5;scan)))
    plan = recommend(MersenneTwister(184),problem,InfectionDate(1);schedule,chains=1,
                     pilot=(refine=0,warmup=1,sweeps=4,batches=2))
    sampler = plan.assessment.sampler
    timing = only(eachrow(sampler.timing))
    @test timing.date_groups == 5
    @test timing.dates_per_sweep == 1+n
    @test timing.date_attempts == 4*(1+n)
    @test ismissing(timing.date_changes)
    @test timing.expected_untouched_dates ≈ (0.8*(1-n/5))^4
    @test isequal(timing.untouched_dates,scan === :pass ? 0. : missing)
    @test sampler.moves.attempts == [4,4]
  end
end

@testset "Drop incomplete date passes from the comparison" begin
  model = ILM(Population(DataFrame(id=1:3)), SI(0.3); initial=fill(:S,3),window=(0.,8.))
  p = InferenceProblem(model;constraints=CaseReports([2.,4.,6.];delay=(0.,1.)))
  clock = Ref(0.)
  calls = Ref(0)
  function interrupt(strategy,chain,steps,warmup)
    calls[] += 1
    # Four complete rounds of three schedules and two chains, then
    # interrupt the first chain's fifth sweep after it finishes.
    calls[] == 25 && (clock[] = 2.)
    return 0.1
  end
  a = recommend(MersenneTwister(91),p,InfectionDate(1);chains=2,
                pilot=(seconds=1.,refine=0,warmup=0,sweeps=8,batches=2,threaded=true),
                _clock=() -> clock[],_cost=interrupt)
  report = a.assessment.sampler
  @test !report.threaded
  @test report.rounds == 4
  @test sum(report.effort.measured) == 25
  @test sum(report.effort.included) == 24
  @test report.timing.date_attempts == [8,16,24]
  @test all(x -> size(x) == (4,2), report.traces.values)
  @test a.assessment.overrun == 1.
end

@testset "Both planning entry points run the same trials" begin
  people = Population(DataFrame(id=1:3))
  model = ILM(people,SI(0.25);initial=fill(:S,3),window=(0.,9.))
  problem = InferenceProblem(model;constraints=CaseReports([3.,5.,7.];delay=(0.,2.)))
  fit = start!(MersenneTwister(81),MCMC(problem),2)
  q = InfectionDate(1)
  limits = (warmup=17,sweeps=33,batches=3)
  a = tune_sampler(MersenneTwister(82),fit,q;limits...)
  b = recommend(MersenneTwister(82),fit,q;pilot=limits).assessment.sampler
  @test !b.threaded
  @test a.seeds == b.seeds
  @test a.effort == b.effort
  @test isequal(a.traces.values,b.traces.values)
  @test a.timing.date_changes == b.timing.date_changes
  @test a.timing.untouched_dates == b.timing.untouched_dates
  # Scheduling can change the timing-based ranking. Every candidate
  # must still take the same steps from its private starting states.
  concurrent = tune_sampler(MersenneTwister(82),fit,q;limits...,threaded=true)
  @test concurrent.threaded == (Threads.nthreads() > 1)
  @test concurrent.seeds == a.seeds
  @test concurrent.effort == a.effort
  @test isequal(concurrent.traces.values,a.traces.values)
  @test isequal(select(concurrent.moves,Not(:seconds)),select(a.moves,Not(:seconds)))
  @test all(c -> isempty(c.stats) && iszero(c.iterations),fit.markov_chains)

  # A whole pass visits each group once. Restoring between passes must
  # leave both the sequence of changes and the next shuffle unchanged.
  sweep = Schedule(ShiftEventTime(0.45;scan=:pass))
  whole = deepcopy(fit)
  iterate!(whole,9,sweep)
  iterate!(fit,4,sweep)
  continued = mktemp() do _, file
    serialize(file,fit)
    seekstart(file)
    deserialize(file)
  end
  iterate!(continued,5,sweep)
  for (left,right) in zip(continued.markov_chains,whole.markov_chains)
    @test [d.history.events for d in left.draws] == [d.history.events for d in right.draws]
    @test only(values(left.stats)).attempts == 27
    @test length(only(values(left.stats)).attempted_dates) == 3
    @test rand(copy(left.chain_rng)) == rand(copy(right.chain_rng))
  end
  @test_throws ArgumentError ShiftEventTime(0.5;scan=:typo)
end

@testset "A failed pilot cannot change another schedule or the supplied chains" begin
  model = ILM(Population(DataFrame(id=[1])),SIS(0.25,0.25);initial=[:S],window=(0.,1.))
  fit = MCMC(model)
  rng = MersenneTwister(70)
  # Preparation uses the first chain. The second has more jumps than
  # the conditional grid can hold, even without any virtual jumps.
  crowded = [Event(1,isodd(i) ? (:S=>:I) : (:I=>:S),i/20) for i in 1:18]
  for h in (History(model,Event[]),History(model,crowded))
    start!(rng,fit;history=h)
  end
  question = EverInfected(1;estimator=:draw)
  initial = deepcopy(fit.markov_chains)
  function trial(threaded,cost=nothing)
    pilot = (;threaded,refine=0,warmup=0,sweeps=18,batches=3,
              sampler=(strategies=[:conditional,:forward],))
    return recommend(MersenneTwister(72),fit,question;max_grid=16,pilot,_cost=cost).assessment.sampler
  end
  serial, parallel = trial(false),trial(true)
  @test parallel.threaded == (Threads.nthreads() > 1)
  @test parallel.skipped.schedule_id == [1]
  @test occursin("max_grid",only(parallel.skipped.reason))
  @test parallel.timing.schedule_id == [2]
  @test parallel.seeds == serial.seeds
  @test parallel.effort == serial.effort
  @test 0 < first(parallel.effort.measured) <= 18
  @test parallel.effort.measured[2:end] == [0,18,18]
  @test parallel.effort.included == [0,0,18,18]
  @test isequal(parallel.traces.values,serial.traces.values)
  @test isequal(select(parallel.moves,Not(:seconds)),select(serial.moves,Not(:seconds)))

  # An unexpected callback error must reach the caller. A threaded
  # comparison must also wait for the other trial to finish.
  completed = Threads.Atomic{Int}(0)
  function fail_one(strategy,chain,steps,warmup)
    strategy === :conditional && error("pilot callback failed")
    Threads.atomic_add!(completed,steps)
    return 0.01
  end
  failure = try
    trial(true,fail_one)
  catch err
    err
  end
  if Threads.nthreads() > 1
    @test failure isa CompositeException
    @test completed[] == 36
  else
    @test failure isa ErrorException
  end
  @test occursin("pilot callback failed",sprint(showerror,failure))
  for (chain,before) in zip(fit.markov_chains,initial)
    @test chain.current.history.events == before.current.history.events
    @test chain.iterations == before.iterations == 0
    @test isempty(chain.stats)
    @test rand(copy(chain.chain_rng)) == rand(copy(before.chain_rng))
  end
end

@testset "A plan can exchange unassigned dates from either starting order" begin
  people = Population(DataFrame(id=1:3))
  rates = SourceRates(0.,[0. 99. 0.; 99. 0. 0.; 1. 1. 0.])
  for family in (ILM,TNILM)
    model = family(people,SI(rates);initial=[:S,:S,:I],window=(0.,3.))
    p = InferenceProblem(model;constraints=Pathogen.UnorderedCaseDates([1,2],[1.,2.]),
                         fixed_paths=Dict(3=>Event[]))
    initial = MCMC(p)
    for (i,j) in ((1,2),(2,1))
      h = History(model,[Event(i,:S=>:I,1.),Event(j,:S=>:I,2.)])
      start!(MersenneTwister(i),initial;history=h)
    end
    plan = recommend(MersenneTwister(25),initial,Before(1,2),InfectedBy(1,2);
                     pilot=(warmup=1,sweeps=8,batches=2))
    @test plan.strategy === :exchange
    @test first(plan.moves) isa SwapPaths
    @test !plan.assessment.sampler.ranked
    @test !plan.frozen
    result = infer(MersenneTwister(26),p,plan;warmup=0,sweeps=24)
    for chain in result.markov_chains
      @test Set(first(d.history).individual for d in chain.draws) == Set([1,2])
      @test all(d -> [e.time for e in d.history] == [1.,2.],chain.draws)
      @test all(d -> isfinite(logtarget(p,d.state)),chain.draws)
    end
  end
end
