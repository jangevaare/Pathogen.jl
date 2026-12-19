@testset "Pilot errors include gaps between episodes" begin
  # Two batches with influences [-2,0] and [0,2] have means -1 and 1.
  values = reshape(Union{Float64,Missing}[1.,missing,missing,3.],4,1)
  a = Pathogen._batch_errors(values,2)
  @test a.mean == 2.
  @test a.occurrence == .5
  @test a.mcse == 1.
  @test a.occurrence_mcse == 0.
  # Complete disagreement between two otherwise flat chains.
  v = Pathogen._batch_errors([zeros(4) ones(4)],2)
  @test v.mcse == .5
  @test v.flat
  @test ismissing(Pathogen._batch_errors(fill(missing,4,1),2).mean)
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
