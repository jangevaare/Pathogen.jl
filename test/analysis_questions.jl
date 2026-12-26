@testset "Questions about a realized recurrent route" begin
  rng = StableRNG(903)
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:3))
  initial,window = [:I,:S,:S],(0.,5.)
  rates = (acquire=SourceRates(1.,ones(3,3)),recover=1.)
  model = EpidemicModel(TNILM,g,pop,initial,window,rates)
  events = [Event(12,2,:acquire,1.),Event(13,1,:recover,2.),Event(23,3,:acquire,2.5),
            Event(53,2,:recover,3.),Event(99,2,:acquire,4.)]
  h = History(g,initial,window,events)
  short = History(g,initial,window,events[1:end-1])
  links = [Transmission(EpisodeID(2,12),EpisodeID(1,0)),
           Transmission(EpisodeID(3,23),EpisodeID(2,12)),
           Transmission(EpisodeID(2,99),EpisodeID(3,23))]
  alternative = copy(links)
  alternative[2] = Transmission(EpisodeID(3,23),nothing)
  fit = MCMC(model)
  start!(rng,fit;history=h,sources=links)
  start!(rng,fit;history=short,sources=links[1:2])
  start!(rng,fit;history=h,sources=alternative)

  route = TransmissionRoute((1,0),2,3,(2,2))
  cohort = ReproductionNumber(from=0.,to=1.,cutoff=5.)
  callback = InferenceQuestion("total events",d -> length(d.history))
  # Person 1 was infectious at entry but never reacquired in this draw.
  questions = (EverInfected(1;estimator=:draw),InfectiousAt(1,0.;estimator=:draw),
               EpisodeCount(2),InfectionDate(2;episode=2),
               Before(2,3;episode=2),InfectedBy(2,3;episode=2,estimator=:draw),
               IntroductionCount(),route,cohort,callback)
  plan = sampling_plan(fit,questions...)
  rows = question_draws(fit,questions;burnin=0)
  @test isequal(rows,question_draws(fit,plan;burnin=0))
  @test rows.chain == repeat(1:3;inner=length(questions))
  @test all(iszero,rows.sweep)
  @test isequal(rows.value[rows.chain .== 1],[0.,1.,2.,4.,0.,1.,0.,1.,1.,5.])
  # The default averages over person 1's paths given the other two paths.
  # A four-state calculation tracks I and S before and after reacquisition.
  averaged = question_draws(fit,EverInfected(1);burnin=0)
  @test all(==(:conditional),averaged.estimator)
  @test averaged.value[[1,3]] ≈ fill(0.9963878697332768,2)
  @test rows.value[9] == first(cohort_reproduction(h,links,[0.,1.];cutoff=5.).realized_R)
  @test isequal(rows.value[rows.index .== 8],[1.,missing,0.])
  @test posterior_estimates(fit,route;burnin=0).occurrence == [2/3]
  @test posterior_estimates(fit,route;burnin=0).estimate == [0.5]
  @test ismissing(first(posterior_estimates(fit,ReproductionNumber(from=4.5);burnin=0).estimate))
  @test_throws ArgumentError TransmissionRoute(1,(2,0))
  @test_throws ArgumentError ReproductionNumber(to=4.,cutoff=3.)
  @test_throws ArgumentError posterior_estimates(fit,InferenceQuestion("invalid",d -> Inf);burnin=0)

  draws = [mc.current for mc in fit.markov_chains]
  weights = [0.2,0.4,0.4,0.0]
  particles = ParticleFit(fit,plan,3,[draws;draws[1]],weights,log.(weights),[1,2,1,3],DataFrame(),0.)
  particle_rows = question_draws(particles,route)
  @test particle_rows.ancestor == [1,2,1,3]
  @test particle_rows.particle == [1,2,3,4]
  @test particle_rows.weight == weights
  @test isequal(particle_rows.value,[1.,missing,0.,missing])
  weighted = posterior_estimates(particles)
  @test weighted.estimate[[3,4,7,8,9]] ≈ [1.6,4.,0.4,1/3,0.6]
  @test weighted.occurrence[8] ≈ 0.6
  @test weighted.used[8] == 2
  @test weighted.effective_particles[8] ≈ 9/5
  @test weighted.effective_lineages[8] ≈ 1.

  rare = ParticleFit(fit,plan,2,draws[[2,1]],[1.,0.],[0.,-800.],[1,2],DataFrame(),0.)
  rare_route = posterior_estimates(rare,route)
  @test rare_route.occurrence == [0.]
  @test rare_route.log_occurrence == [-800.]
  @test rare_route.estimate == [1.]

  marginal = MCMC(EpidemicModel(ILM,g,pop,initial,window,rates))
  start!(rng,marginal;history=h)
  introduced = TransmissionRoute(2,3,(2,2);introduced=true)
  estimates = posterior_estimates(marginal,(route,introduced,IntroductionCount(),cohort);burnin=0)
  @test estimates.estimate ≈ [1/8,1/8,1.5,0.5]
  @test estimates.estimator == fill(:conditional,4)
  total = MCMC(EpidemicModel(ILM,g,pop,initial,window,(acquire=1.,recover=1.)))
  @test_throws ArgumentError sampling_plan(total,route)
end

@testset "A tied link follows recorded event order while Before stays strict" begin
  g = DiseaseGraph(SI)
  pop = Population(DataFrame(id=1:2))
  initial,window = [:S,:S],(0.,3.)
  model = EpidemicModel(TNILM,g,pop,initial,window,
                        (infection=SourceRates(1.,ones(2,2)),);conditioning=:legacy)
  h = History(g,initial,window,[Event(2,2,:infection,1.),Event(1,1,:infection,1.)];ties=:course)
  links = [Transmission(EpisodeID(1,1),nothing),Transmission(EpisodeID(2,2),EpisodeID(1,1))]
  fit = MCMC(model;hidden=Int[])
  questions = (Before(1,2),Before(2,1),TransmissionRoute(1,2),
               ReproductionNumber(from=0.,to=1.),ReproductionNumber(from=1.))
  plan = sampling_plan(fit,(ResampleSources(),),questions...)
  d = HistoryDraw(h,NamedTuple(),links,HistoryScore(0.,0.,0.,0.,0.))
  result = ParticleFit(fit,plan,1,[d],[1.],[0.],[1],DataFrame(),0.)
  @test isequal(question_draws(result).value,[0.,0.,1.,0.5,missing])
  @test posterior_estimates(result).occurrence == [1.,1.,1.,1.,0.]
end

@testset "Named parameters come from saved one-pass particle states" begin
  pop = Population(DataFrame(id=1:2))
  obs = EventObservations{SI}([-Inf,1.5],Union{Nothing,RNASeq}[nothing,RNASeq("A")])
  unit(p,pop,i) = 1.
  rates = RiskFunctions{SI}((p,pop,i) -> p[1],unit,(p,pop,i,j) -> 0.3,unit)
  none = UnivariateDistribution[]
  priors = RiskPriors{SI}(UnivariateDistribution[Gamma(2,0.2)],none,none,none)
  fit = MCMC(obs,EventExtents{SI}(1.),pop,[State_I,State_S],rates,priors,JC69,
             UnivariateDistribution[Gamma(2,0.2)])
  events = Events{SI}([-Inf,1.])
  p = (risk=RiskParameters{SI}([0.2],Float64[],Float64[],Float64[]),substitution=JC69(0.6))
  network = TransmissionNetwork(History(events),[Transmission(EpisodeID(2,2),EpisodeID(1,0))])
  d = HistoryDraw(events,p,network,HistoryScore(0.,0.,0.,0.,0.))
  plan = sampling_plan(fit)
  result = ParticleFit(fit,plan,1,[d],[1.],[0.],[1],DataFrame(),0.)
  questions = (ParameterValue(:ϵ₁),ClockRate(:λ))
  @test question_draws(result,questions).value ≈ [0.2,0.6]
  @test posterior_estimates(result,questions).estimate ≈ [0.2,0.6]
  @test_throws ArgumentError posterior_estimates(result,ParameterValue(:unknown))

  values = reshape([0.,0.,1.,0.,0.,1.,1.,1.],8,1)
  examine(q) = Pathogen._pilot_error(fit,q,:draw,values,2,1.)
  @test examine(TransmissionRoute((1,0),2)).flag === :varying
  @test examine(ReproductionNumber()).flag === :varying
  @test examine(ReproductionNumber(to=0.25)).flag === :insufficient

  # One-pass base frequencies are represented by priors, but the
  # proposal covariance deliberately contains only the free rates.
  substitution_priors = UnivariateDistribution[Gamma(2,0.2);
      [DiscreteNonParametric([x],[1.]) for x in (1/16,2/16,5/16,8/16)]]
  freq_fit = MCMC(obs,EventExtents{SI}(1.),pop,[State_I,State_S],rates,priors,F81,substitution_priors)
  sm = Pathogen.generate(StableRNG(905),F81,substitution_priors)
  parameters = (risk=p.risk,substitution=sm)
  state = HistoryDraw(events,parameters,network,d.score)
  push!(freq_fit.markov_chains,Pathogen._chain(SI,PhyloILM,state,nothing,nothing))
  name = last(propertynames(sm))
  frequency = Pathogen._pilot_error(freq_fit,ParameterValue(name),:draw,
                                    fill(getproperty(sm,name),8,1),2,1.)
  @test frequency.flag === :fixed && iszero(frequency.error)
end

@testset "Pilot denominators use fixed episodes and cohort bounds" begin
  g = DiseaseGraph(:SIS)
  initial,window = [:I,:S,:S],(0.,5.)
  model = EpidemicModel(TNILM,g,Population(DataFrame(id=1:3)),initial,window,
                        (acquire=SourceRates(1.,ones(3,3)),recover=1.))
  h = History(g,initial,window,[Event(1,2,:acquire,1.),Event(2,3,:acquire,2.)])
  links = [Transmission(EpisodeID(2,1),EpisodeID(1,0)),Transmission(EpisodeID(3,2),EpisodeID(2,1))]
  rng = StableRNG(906)
  fixed = MCMC(model;hidden=Int[])
  uncertain = MCMC(model)
  for fit in (fixed,uncertain)
    start!(rng,fit;history=h,sources=links)
  end
  bounded = MCMC(model;constraints=[EventWindow(2,:acquire,1.),EventWindow(3,:acquire,2.)])
  route = TransmissionRoute((1,0),2,3)
  cohort = ReproductionNumber(from=0.5,to=1.)
  values = reshape([0.,0.,1.,0.,0.,1.,1.,1.],8,1)
  score(fit,q) = Pathogen._pilot_error(fit,q,:draw,values,2,1.)
  for q in (route,cohort)
    @test score(fixed,q).flag === :varying
    @test score(bounded,q).flag === :varying
    @test score(uncertain,q).flag === :insufficient
    known = Pathogen._pilot_error(fixed,q,:conditional,fill(0.5,8,1),2,1.)
    @test known.flag === :fixed && iszero(known.error)
  end
  @test score(bounded,ReproductionNumber(from=1.,to=1.5)).flag === :insufficient
end

@testset "Question results use the cold draw of a tempered run" begin
  rng = StableRNG(904)
  g = DiseaseGraph(SI)
  genetic = GeneticData(p -> JC69(p.clock),[SequenceSample(1,1,2.,DNASeq("A"))])
  model = EpidemicModel(PhyloILM,g,Population(DataFrame(id=1:2)),[:I,:S],(0.,4.),
                        (infection=SourceRates(1.,ones(2,2)),);genetics=genetic)
  fit = MCMC(model;parameters=(clock=0.25,),priors=(clock=Gamma(2,0.2),),hidden=Int[])
  h = History(g,[:I,:S],(0.,4.),[Event(42,2,:infection,1.)])
  links = [Transmission(EpisodeID(2,42),EpisodeID(1,0))]
  start!(rng,fit;history=h,sources=links)
  questions = (ClockRate(),TransmissionRoute((1,0),2))
  plan = sampling_plan(fit,(ResampleSources(),),questions...)
  result = TemperedMCMC(rng,fit,plan;powers=(1.,0.))
  @test isequal(question_draws(result;burnin=0),question_draws(result.cold,questions;burnin=0))
  @test posterior_estimates(result;burnin=0).estimate ≈ [0.25,1.]
  @test_throws ArgumentError sampling_plan(fit,TransmissionRoute((1,0),2;estimator=:conditional))
end
