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
  @test pilot.plan.moves === (ResampleSources(),)
  @test isempty(pilot.diagnostics.pairs) && pilot.clock === nothing
  @test_throws ArgumentError tune_transmission(fit; clock=:clock)
  manual = sampling_plan(fit, (ResampleSources(), UpdateParameters(covariance=:prior)))
  fixed = tune_transmission(StableRNG(2133), fit, manual; warmup=1, sweeps=2)
  @test fixed.plan.moves[2].covariance === :prior
  @test fixed.moves.infeasible[2] == 2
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
  @test Pathogen._positive_clock(Gamma(2,0.1))
  @test !Pathogen._positive_clock(Normal())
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

@testset "A closed population cannot have two introductions" begin
  fit = compact_clock_risk((p,pop,i) -> 0.)
  rng = StableRNG(7350)
  start!(rng, fit; attempts=10, progress=false)
  @test !Pathogen._possible_introductions(fit,first(fit.markov_chains).current)
  trial = tune_transmission(rng,fit; warmup=1, sweeps=2, clock=nothing)
  @test !haskey(trial.plan.options,:extra_moves)
  @test any(s -> occursin("No final pilot history",s), trial.plan.notes)
end

@testset "Preserve one-pass pilots with tied reports" begin
  pop = Population(DataFrame(id=1:2))
  unit(p,pop,i) = 1.
  rf = RiskFunctions{SIR}((p,pop,i) -> p[1],unit,(p,pop,i,j) -> 0.,unit,unit)
  priors = RiskPriors{SIR}(UnivariateDistribution[Uniform(.75,1.25)],
                            (UnivariateDistribution[] for _ in 1:4)...)
  fit = MCMC(EventObservations{SIR}([2.,2.],[4.,4.]), EventExtents{SIR}(1.,0.), pop, rf, priors)
  rng = StableRNG(96)
  start!(rng,fit;attempts=4,progress=false)
  pilot = tune_transmission(rng,fit,sampling_plan(fit;strategy=:course);warmup=1,sweeps=2)
  @test pilot.diagnostics.trace.introductions == [2,2]
  @test !haskey(pilot.plan.options,:extra_moves)
  @test any(note -> occursin("Keep one-pass",note), pilot.plan.notes)
  iterate!(rng,fit,2,pilot.plan;progress=false,distributed=false)
  @test all(d -> replay(fit,d) ≈ d.score, first(fit.markov_chains).draws)
end

@testset "Target disagreeing directions, preserving a broad schedule" begin
  risk = [0. 99. 0.; 99. 0. 0.; 1. 1. 0.]
  pop = Population(DataFrame(id=1:3))
  m = EpidemicModel(TNILM, SI, pop, [:S,:S,:I], (0.,3.), (infection=SourceRates(0.,risk),))
  fit = MCMC(m)
  for (i,j) in ((1,2),(2,1))
    h = History(m.graph,m.initial,m.window,[Event(i,i,:infection,1.), Event(j,j,:infection,2.)])
    links = [Transmission(EpisodeID(i,i),EpisodeID(3,0)), Transmission(EpisodeID(j,j),EpisodeID(i,i))]
    start!(StableRNG(53),fit;history=h,sources=links)
  end
  report = transmission_diagnostics(fit;burnin=0)
  @test report.overlap.shared_mass == [1.]
  @test report.directions.contrast == [1.]
  @test report.directions.forward_chain == [1]
  @test report.directions.reverse_chain == [2]
  target = ReverseTransmission(pair=(1,2))
  @test Pathogen._direction_moves(report.directions,[1,2],0.2,1) === (target,)
  @test isempty(Pathogen._direction_moves(report.directions,[2],0.2,1))
  @test isempty(Pathogen._direction_moves(report.directions,[1,2],0.2,0))
  rows = DataFrame(person1=[1,1,2,1],person2=[2,2,3,3],contrast=[0.9,0.8,0.6,0.1])
  notes = String[]
  @test Pathogen._direction_moves(rows,1:3,0.2,1,notes) === (target,)
  @test occursin("2 disputed directions",first(notes))
  @test length(Pathogen._direction_moves(rows,1:3,0.2,typemax(UInt))) == 2
end
