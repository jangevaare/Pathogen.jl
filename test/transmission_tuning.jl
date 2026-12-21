@testset "Update a named acquisition while preserving the rest" begin
  fit, draw, (a,b,c,parent,entry) = introduction_recurrence()
  work = LikelihoodWorkspace(fit.problem.model)
  @test_throws ArgumentError ResampleSources(0)
  @test_throws ArgumentError ResampleSources(1; episode=0)
  @test_throws ArgumentError apply_move(StableRNG(1),ResampleSources(8),fit.problem,draw,work)
  missing_b = ResampleSources(5; episode=3)
  @test apply_move(StableRNG(1),missing_b,fit.problem,draw,work) === draw
  @test work.outcome === :infeasible
  start!(StableRNG(14), fit; history=draw.history, sources=draw.sources)
  iterate!(StableRNG(254), fit, 6; moves=(ResampleSources(5; episode=2),))
  for d in first(fit.markov_chains).draws
    @test all(t -> t.child == b || t in draw.sources, d.sources)
    @test d.score ≈ replay(fit,d)
  end
  pilot = tune_transmission(StableRNG(2132),fit; warmup=0, sweeps=6)
  @test any(m -> m isa JointIntroductions, pilot.plan.moves)
  @test isempty(pilot.diagnostics.pairs) && pilot.clock === nothing
  @test_throws ArgumentError tune_transmission(fit; clock=:clock)
end

@testset "Estimate a joint direction using within-chain variation" begin
  group = [Pathogen._ClockMoments(), Pathogen._ClockMoments()]
  for j in (1,2), x in (-1.,0.,1.)
    Pathogen._clock_observation!(group[j], x + j*50, -x/2 + j*10)
  end
  learned = Pathogen._learn_clock(group, ClockShift(slope=1., people=(2,)), 0.5)
  @test learned.slope ≈ -0.5 && learned.correlation ≈ -1.0
  @test learned.width ≈ 2.
  @test learned.move === ClockShift(slope=-0.5, width=2., people=(2,))
  flat = Pathogen._learn_clock([Pathogen._ClockMoments()], ClockShift(slope=1), 0.)
  @test ismissing(flat.correlation) && flat.move === nothing
end

@testset "Transmission pilots are private and their schedules freeze" begin
  fit, h, external, internal = powered_fixture(hidden=[2],estimate=true,constrained=true)
  rng = StableRNG(5051)
  @test_throws ArgumentError tune_transmission(rng,fit)
  for links in (internal, external)
    start!(rng,fit; history=h,sources=links)
  end
  starts = [deepcopy(mc.chain_rng) for mc in fit.markov_chains]
  @test_throws ArgumentError sampling_plan(fit,())
  manual = (ConditionalPath(),UpdateParameters(),ResampleSources())
  plan = sampling_plan(fit,manual,InferenceQuestion(:date,2))
  @test plan.strategy === :manual && plan.moves === manual && plan.path_attempts == 1
  result = tune_transmission(rng,fit,plan;warmup=4,sweeps=6,min_correlation=0.)
  @test result.plan.frozen && !plan.frozen
  @test result.clock.observations == 12
  @test nrow(result.diagnostics.trace) == 12
  @test isempty(move_diagnostics(fit)) && all(mc -> length(mc.draws) == 1, fit.markov_chains)
  for (old,mc) in zip(starts,fit.markov_chains)
    @test rand(old) == rand(deepcopy(mc.chain_rng))
    @test isempty(mc.tuning)
  end
  @test_throws ArgumentError iterate!(fit,3,result.plan;adapt_until=2)
  iterate!(fit,3,result.plan)
  iterate!(fit,2,result.plan)
  @test all(mc -> length(mc.draws) == 6, fit.markov_chains)
  @test all(d.score ≈ replay(fit,d) for mc in fit.markov_chains for d in mc.draws)
  @test nrow(question_draws(fit,result.plan)) == 10
  @test_throws ArgumentError tune_transmission(rng,fit; min_present=0)
  @test_throws ArgumentError tune_transmission(rng,fit; clock=:other)
  @test_throws ArgumentError tune_transmission(rng,fit; threshold=1.1)
  @test_throws ArgumentError tune_transmission(rng,fit; min_correlation=-0.1)
end

@testset "One-pass transmission pilots and split clock updates" begin
  fit = compact_clock_fixture()
  rng = StableRNG(1657)
  start!(rng, fit, 2; attempts=10, progress=false)
  result = tune_transmission(rng,fit;warmup=3,sweeps=6,min_correlation=0.)
  @test result.plan.frozen && result.clock.name === :clock
  @test result.clock.observations == 12
  @test any(m -> m isa JointIntroductions, result.plan.options.extra_moves)
  @test all(mc -> length(mc.draws) == 1, fit.markov_chains)
  iterate!(rng,fit,4,result.plan;progress=false,distributed=false)
  @test all(d.score ≈ replay(fit,d) for mc in fit.markov_chains for d in mc.draws)
  @test transmission_diagnostics(fit).trace.sweep == [1,2,3,4,1,2,3,4]
end
