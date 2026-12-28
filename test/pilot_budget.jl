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
  @test short.assessment.starts.refined == [0,0]
  @test short.strategy === rules.strategy
  @test short.estimators == rules.estimators
  @test first(short.starts).history.events == first(ready.starts).history.events

  measured = recommend(rng,problem,questions...;starts=ready.starts,
    pilot=(warmup=3,sweeps=6,batches=2,scales=(1.,1.)))
  @test measured.assessment.status === :ranked
  @test measured.assessment.rounds == 6
  @test measured.assessment.sampler.warmup == 3
  @test length(measured.assessment.sampler.seeds) == 2
  @test all(==(6),measured.assessment.sampler.moves.attempts)
  @test measured.assessment.sampler.comparisons.estimate[1:2] ≈ [5/17,2/17]
  @test posterior_estimates(infer(rng,problem,measured;warmup=0,sweeps=3)).estimate ≈ [5/17,2/17]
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
  for (chain,counts) in ((whole,(11,)),(pieces,(2,5,1,3)))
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
end
