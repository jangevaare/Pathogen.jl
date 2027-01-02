struct AlternativePath end
Pathogen.apply_move(rng,::AlternativePath,problem,draw,work) =
  apply_move(rng,ConditionalPath(),problem,draw,work)
Pathogen.updates_path(::AlternativePath,i,pinned) = true

@testset "Inspect and run a recommendation from a model or its records" begin
  T = log(4.)
  tests = VisitSchedule([(1,T)];sensitivity=.8,specificity=.9)
  m = ILM(Population(DataFrame(id=[1])),:SIS,(acquire=.5,recover=.5);
          initial=[:S],window=(0.,T),observations=tests)
  data = [false]
  qs = [EverInfected(1),InfectiousAt(1,T)]
  plan = recommend(m;questions=qs,data=data)
  @test plan.assessment.capabilities.recurrence
  @test plan.assessment.outbreak.observed.visits[1].negative == 1
  @test plan.schedule.path_attempts == 1
  @test occursin("one hidden person",sprint(show,plan))
  # A recommendation carries its schedule's explanation exactly once.
  selection(p) = only(filter(note -> occursin("attempt",note),p.notes))
  @test selection(plan) == selection(sampling_plan(MCMC(m;data=data),qs...))
  result = infer(StableRNG(5830),m,plan;chains=2,warmup=2,sweeps=4,save_every=2)
  @test result.plan === plan
  @test result.evidence.data === data
  @test all(mc -> mc.saved_sweeps == [0,4,6],result.markov_chains)
  @test posterior_estimates(result).estimate ≈ [5/17,2/17]
  @test nrow(question_draws(result)) == 8
  iterate!(result,2,result.plan;save_every=2)
  @test all(mc -> mc.saved_sweeps == [0,4,6,8],result.markov_chains)
  @test !(:markov_chains in propertynames(Pathogen._model_only(result)))
  @test_throws ArgumentError infer(m,plan;questions=qs)
  @test_throws ArgumentError infer(m,plan;algorithm=:tempering)
  @test_throws ArgumentError infer(m,plan;algorithm=:smc)
  @test_throws ArgumentError infer(m;data=data,schedule=Schedule(ShiftEventTime(.2)))
  @test_throws ArgumentError recommend(m;data=data,schedule=Schedule(ResamplePath()),path_attempts=2)
  @test_throws ArgumentError recommend(m;data=data,source_proposals=1)
  @test_throws ArgumentError recommend(m;data=data,pilot=(sampler=(sweeps=8,),))
  @test_throws ArgumentError posterior_estimates(MCMC(m;data=data))
  @test_throws ArgumentError infer(HistoryObservations(m,[true]),plan;chains=1)
  records = HistoryObservations(m,data)
  manual = recommend(records,qs;schedule=Schedule(ResamplePath();path_attempts=3))
  @test manual.strategy === :manual
  @test manual.path_attempts == 3
  @test occursin("3 attempts",selection(manual))
  split = infer(StableRNG(33),records,manual;chains=1,warmup=Int32(1),sweeps=2)
  @test split.plan === manual
  iterate!(split,2,manual)
  uninterrupted = infer(StableRNG(33),records,manual;chains=1,warmup=1,sweeps=4)
  @test question_draws(split).value == question_draws(uninterrupted).value
  @test rand(copy(first(split.markov_chains).chain_rng)) ==
        rand(copy(first(uninterrupted.markov_chains).chain_rng))
  custom = infer(StableRNG(12),records;chains=1,schedule=Schedule(AlternativePath()),sweeps=2)
  @test first(custom.markov_chains).iterations == 3
  @test infer(StableRNG(33),records;questions=qs,chains=1,sweeps=2).plan.estimators == plan.estimators
end

@testset "An interacting SIS fit answers the same questions across starts" begin
  base,h = history_fixture()
  rng = StableRNG(283)
  start!(rng,base,2;history=h)
  q = (EverInfected(1;estimator=:conditional),InfectiousAt(1,log(4.);estimator=:conditional))
  plan = recommend(rng,base,q;pilot=(sampler=(warmup=1,sweeps=4,batches=2,strategies=[:conditional]),))
  @test !plan.frozen && plan.assessment.status === :assessed
  trial = infer(rng,base,plan;sweeps=3,warmup=1)
  ref = interaction_oracle(first(h).time,.8)
  @test posterior_estimates(trial).estimate ≈ [ref.acquired,ref.infectious]
  @test all(mc -> mc.iterations == 0,base.markov_chains)
  @test all(mc -> mc.iterations == 4,trial.markov_chains)
  @test all(mc -> mc.current.score ≈ replay(trial,mc.current),trial.markov_chains)
  @test_throws ArgumentError infer(base,plan;chains=1)
end

@testset "One genetic plan for chains, replicas and weighted histories" begin
  fit,h,external,_ = powered_fixture()
  rng = StableRNG(139)
  ladder = (tempering=(powers=(1.,0.),warmup=0,sweeps=2,swap_every=1),)
  @test_throws ArgumentError infer(rng,fit;algorithm=:smc,pilot=ladder)
  start!(rng,fit;history=h,sources=external)
  temperature_plan = recommend(rng,fit;pilot=ladder)
  @test !temperature_plan.frozen
  direct = TemperedMCMC(rng,fit,temperature_plan)
  @test direct.powers == (1.,0.) && direct.swap_every == 1
  @test TemperedMCMC(rng,fit,temperature_plan;swap_every=3).swap_every == 3
  q = InfectedBy(2,1)
  plan = recommend(rng,fit,q;source_proposals=2,
        pilot=(transmission=(warmup=0,sweeps=3,max_pairs=0,max_sources=0),
               tempering=(powers=(1.,0.),warmup=0,sweeps=2,swap_every=1)))
  @test plan.assessment.tempering.powers == (1.,0.)
  @test plan.assessment.transmission !== nothing
  @test !plan.frozen && first(plan.moves).proposals == 2
  draws = infer(rng,fit,plan;warmup=0,sweeps=4)
  run = infer(rng,fit,plan;algorithm=:tempering,warmup=1,sweeps=4)
  weighted = infer(rng,fit,plan;algorithm=:smc,sweeps=1,options=(particles=4,powers=(0.,1.)))
  @test run.powers == (1.,0.) && run.swap_every == 1
  @test length(weighted.weights) == 4
  mismatch = -expm1(-.5)
  for analysis in (draws,run,weighted)
    @test first(posterior_estimates(analysis).estimate) ≈ 2mismatch/(1+2mismatch)
  end
  @test first(fit.markov_chains).iterations == 0
  @test_throws ArgumentError infer(fit,plan;algorithm=:smc,chains=2)
  @test_throws ArgumentError infer(fit,plan;algorithm=:smc,threaded=true)
  @test_throws ArgumentError infer(fit,plan;algorithm=:unknown)
end
