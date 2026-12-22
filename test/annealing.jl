@testset "Particle weights and the next power" begin
  logw = log.([0.25,0.75])
  x = logw .- 1e4
  @test Pathogen._normalize_particles!(x) ≈ -1e4
  @test x ≈ logw
  ll = [log(0.5),0.]
  @test Pathogen._relative_cess(logw,ll,1.) ≈ 49/52
  @test Pathogen._relative_cess(logw,ll .- 1e5,1.) ≈ 49/52
  @test Pathogen._next_power(logw,ll,0.,0.9) == 1.
  @test Pathogen._next_power(logw,2 .* ll,0.,49/52) ≈ 0.5
  @test Pathogen._next_power(logw,fill(-1e24,2),0.,0.99) == 1.
  @test Pathogen._systematic_indices(ParticleTape([0.]),[0.,0.25,0.,0.75],4) == [2,4,4,4]
  @test Pathogen._systematic_indices(ParticleTape([prevfloat(1.)]),[1.,0.],2) == [1,1]
  ancestors = [Pathogen._systematic_indices(ParticleTape([u]),[0.125,0.875],4)
               for u in (0.25,0.75)]
  @test sum(count(==(1),ids) for ids in ancestors) == 1
end

@testset "Anneal the two possible parents against independent weights" begin
  fit,h,outside,from_a = powered_fixture()
  plan = sampling_plan(fit,InferenceQuestion(:source,2,1;estimator=:draw),
                       InferenceQuestion(:source,2,1;estimator=:conditional))
  # One draw of each parent from a uniform mixture. The epidemic
  # assignment probabilities are 1/3 and 2/3 and the genetic factors
  # for a mismatch are 1/16 and (1-exp(-0.5))/16.
  m = -expm1(-0.5)
  p = 2m/(1+2m)
  epidemic = log(1.5)-1.5*1.5
  for powers in (nothing, (0.,0.25,0.5,1.), (0.,1.))
    run = annealed_smc(ParticleTape([0.25,0.75]),fit,plan; history=h,particles=2,
                       sweeps=0,source_mix=1.,powers=powers,resample_threshold=0.,conditional_ess=0.96)
    @test run isa ParticleFit
    @test run.weights ≈ [1-p,p]
    @test first(run.stages.log_increment) ≈ epidemic
    @test run.log_normalizer ≈ epidemic+log((1+2m)/48)
    @test sum(run.stages.log_increment) ≈ run.log_normalizer
    @test run.stages.ancestors == fill(2,size(run.stages,1))
    @test run.stages.ess[end] ≈ 1/(p^2+(1-p)^2)
    @test first(run.stages.power) == 0 && last(run.stages.power) == 1
    @test all(x -> x>0,diff(run.stages.power))
    if powers === nothing
      @test size(run.stages,1) > 2
      @test all(x -> x ≈ 0.96,run.stages.conditional_ess[2:end-1])
    end
    @test posterior_estimates(run).estimate ≈ [p,p]
    estimate = particle_estimate(d -> d.sources == from_a,run)
    @test estimate.estimate ≈ p && estimate.occurrence ≈ 1
    @test estimate.effective_lineages ≈ estimate.effective_particles
    @test estimate.effective_particles ≈ last(run.stages.ess)
    @test all(d -> d.score ≈ replay(fit,d),run.draws)
    d = rand(ParticleTape([0.]),run)
    @test d.sources == outside && d.sources !== first(run.draws).sources
    @test occursin("weighted particles",sprint(show,run))
  end
  @test isempty(fit.markov_chains)
  @test_throws ArgumentError annealed_smc(ParticleTape([0.25,0.75]),fit,plan;
    history=h,particles=2,sweeps=0,source_mix=1.,conditional_ess=0.96,max_stages=1)
end

@testset "Zero weights, correlated copies and impossible samples" begin
  fit,h,outside,_ = powered_fixture()
  # One proposal fails. The successful branch has probability one half
  # and its inverse weight cancels the two initial attempts.
  function half(rng,problem,p,reference)
    return rand(rng) < 0.5 ? (history=reference,logdensity=-log(2)) : nothing
  end
  run = annealed_smc(ParticleTape([0.6,0.3,0.1,0.4]),fit;history=h,particles=2,sweeps=0,
                     proposal=half,resample_threshold=0.8)
  @test run.ancestors == [2,2]
  @test run.stages.particles == [1,2]
  @test run.stages.resampled == [true,false]
  @test run.stages.ancestors == [1,1]
  @test run.draws[1].history.events !== run.draws[2].history.events
  @test run.draws[1].sources !== run.draws[2].sources
  @test first(run.draws).sources == outside
  @test run.log_normalizer ≈ log(1.5)-1.5*1.5-log(16)
  x = particle_estimate(d -> true,run)
  @test x.effective_lineages == 1 && x.effective_particles == 2
  absent = particle_estimate(d -> missing,run)
  @test absent.occurrence == 0 && ismissing(absent.estimate) && absent.used == 0
  @test_throws ArgumentError particle_estimate(d -> NaN,run)
  @test_throws ArgumentError posterior_estimates(run)
  @test_throws ArgumentError annealed_smc(ParticleTape([0.6,0.9]),fit; history=h,
                                           particles=2,sweeps=0,proposal=half)
  # The only episode now starts after the sample, even at power zero.
  @test_throws ArgumentError annealed_smc(StableRNG(3),fit; history=retime(h,42,3.5),particles=2)
end

@testset "Optional acquisition, nonconstant observations and dates given occurrence" begin
  t = log(4.)
  g = GeneticData(JC69(0.1),[SequenceSample(1,2,t,DNASeq("A"))])
  m = EpidemicModel(PhyloILM,DiseaseGraph(:SIS),Population(DataFrame(id=1:2)),[:S,:I],(0,t),
                    (acquire=SourceRates(0.5,zeros(2,2)),recover=[0.5,0.]); genetics=g)
  visits = VisitSchedule([(1,t)];sensitivity=0.8,specificity=0.9)
  fit = MCMC(m,visits,[false])
  plan = sampling_plan(fit,InferenceQuestion(:ever,1;estimator=:draw),
                            InferenceQuestion(:date,1),InferenceQuestion(:date,1;episode=2),
                            InferenceQuestion(:source,1,0;estimator=:draw))
  # Two specified forward simulations. No jump, then acquisition on
  # day 0.5 and no recovery. Only the test differs in their weights.
  rng = ParticleTape([0.5,0.5],[2.,0.25,2.])
  run = annealed_smc(rng,fit,plan; particles=2,sweeps=0,resample_threshold=0)
  @test run.weights ≈ [9/11,2/11]
  @test run.log_normalizer ≈ log(0.55)-log(4)
  table = posterior_estimates(run)
  @test table.occurrence ≈ [1.,2/11,0.,2/11]
  @test table.used == [2,1,0,1]
  @test table.estimate[[1,2,4]] ≈ [2/11,0.5,1.]
  @test ismissing(table.estimate[3])
  @test table.effective_particles[2:4] ≈ [1.,0.,1.]
  @test table.effective_lineages[2:4] ≈ [1.,0.,1.]
  @test all(d -> d.score ≈ replay(fit,d), run.draws)
end

@testset "Rejuvenate a recurrent graph, dates, parameters and parents" begin
  rng = StableRNG(51)
  sis = particle_sis([EventWindow(1,:acquire,3.)])
  run = annealed_smc(rng,sis;particles=14,sweeps=2,powers=(0.,0.5,1.))
  @test all(d -> first(d.history).time == 3., run.draws)
  @test all(d -> d.score ≈ replay(sis,d), run.draws)
  # The inclusive endpoint is a feasible exact jump, including a sample.
  pop = Population(DataFrame(id=[1]))
  g = GeneticData(JC69(0.1),[SequenceSample(1,1,4.,DNASeq("A"))])
  m = EpidemicModel(PhyloILM,SI,pop,[:S],(0,4),
                    (infection=SourceRates(0.5,zeros(1,1)),); genetics=g)
  pinned = MCMC(m;constraints=[EventWindow(1,:infection,4.)])
  last_day = annealed_smc(rng,pinned;particles=2,sweeps=0)
  @test last_day.log_normalizer ≈ log(0.5)-2-log(4)
  @test all(d -> first(d.history).time == 4.,last_day.draws)

  fit,h,outside,from_a = powered_fixture(hidden=[2],estimate=true,constrained=true)
  start!(rng,fit; history=h,sources=from_a)
  before = deepcopy(first(fit.markov_chains).current)
  plan = sampling_plan(fit,(EventTimeGibbs(),ResampleSources(),UpdateParameters()),
                       InferenceQuestion(:parameter,:clock),InferenceQuestion(:date,2))
  r1 = annealed_smc(StableRNG(991),fit,plan;particles=8,powers=[0.,0.5,1.],sweeps=2)
  r2 = annealed_smc(StableRNG(991),fit,plan;particles=8,powers=[0.,0.5,1.],sweeps=2)
  @test isequal(r1.stages,r2.stages)
  @test r1.weights == r2.weights
  @test !Pathogen._state_changed(first(fit.markov_chains).current,before)
  @test isempty(r1.fit.markov_chains)
  @test sum(r1.stages.moved) > 0
  @test all(d -> d.score ≈ replay(fit,d), r1.draws)
  @test posterior_estimates(r1).estimate[1] ≈
        sum(d.parameters.clock*w for (d,w) in zip(r1.draws,r1.weights))
  @test all(d -> 0.5 <= first(d.history).time <= 1.95,r1.draws)
end

@testset "One-pass stages preserve the epidemic and sequence targets" begin
  for (width,base) in ((0.,0.5),(2.,1.))
    fit = particle_course(width)
    run = annealed_smc(StableRNG(231),fit; powers=(0.,0.65,1.),particles=4,sweeps=2)
    @test run.log_normalizer ≈ log(base/4)
    @test first(run.stages.log_increment) ≈ log(base) atol=1e-12
    @test all(d -> d.score ≈ replay(fit,d), run.draws)
  end
  fit = compact_clock_fixture()
  fit.transmission_network_prior = TNPrior([1.,0.,0.],ones(3,3))
  for strategy in (:joint,:coupled,:course)
    plan = sampling_plan(fit,InferenceQuestion(:source,2,1);strategy=strategy)
    run = annealed_smc(StableRNG(327),fit,plan;particles=4,powers=(0.,1.),sweeps=2)
    @test run.fit.problem !== fit.problem && run.plan.problem === run.fit.problem
    @test all(d -> d.score ≈ replay(fit,d),run.draws)
    @test all(d -> all(t -> t.source !== nothing,d.sources),run.draws)
    @test 0 <= first(posterior_estimates(run).estimate) <= 1
  end
end

@testset "Particle input and support checks" begin
  fit,h,_,_ = powered_fixture()
  rng = StableRNG(142)
  for settings in ((particles=0,),(sweeps=-1,),(resample_threshold=-1.,),(source_mix=1.1,),
                   (conditional_ess=1.,),(conditional_ess=0.,),(max_stages=0,),
                   (powers=(0.,0.8,0.2,1.),),(powers=(0.1,1.),),(powers=[0.,0.9],),
                   (powers=(0.,0.2,1.),max_stages=1))
    @test_throws ArgumentError annealed_smc(rng,fit;history=h,settings...)
  end
  @test_throws ArgumentError annealed_smc(rng,fit)
  @test_throws ArgumentError annealed_smc(rng,particle_course(1.);history=h)
  @test_throws ArgumentError annealed_smc(rng,particle_course(1.);proposal=identity)
  other = MCMC(EpidemicModel(ILM,SI,Population(DataFrame(id=[1])),[:S],(0,1),(infection=1.,)))
  @test_throws ArgumentError annealed_smc(rng,other;particles=1)
  @test_throws ArgumentError annealed_smc(rng,fit;history=h,
    proposal=(rng,problem,p,ref) -> (history=ref,logdensity=-Inf))
end

@testset "A common survival cost cannot erase test probabilities" begin
  pop = Population(DataFrame(id=1:2))
  g = GeneticData(JC69(0.1),[SequenceSample(1,1,0.5,DNASeq("A"))])
  m = EpidemicModel(PhyloILM,SI,pop,[:I,:S],(0,1),
                    (infection=SourceRates(2.0^60,zeros(2,2)),); genetics=g)
  law = CallbackObservation((rng,h,p) -> rand(rng) < p.detection,
                            (h,y,p) -> log(y ? p.detection : 1-p.detection))
  fit = MCMC(m,law,true; parameters=(detection=0.5,),priors=(detection=Uniform(),),hidden=Int[])
  run = annealed_smc(ParticleTape([0.25,0.75]),fit;history=History(m.graph,m.initial,m.window),
                     particles=2,sweeps=0,resample_threshold=0.)
  @test run.weights ≈ [0.25,0.75]
  @test particle_estimate(d -> d.parameters.detection,run).estimate ≈ 0.625
end

@testset "Cancel simulated waiting times before rounding the weights" begin
  pop = Population(DataFrame(id=1:2))
  g = GeneticData(JC69(0.1),[SequenceSample(1,1,0.5,DNASeq("A"))])
  external(p,pop,i,s,period) = 2.0^60 + 512 * p.extra
  m = EpidemicModel(PhyloILM,SI,pop,[:I,:S],(0,1.5),
                    (infection=SourceRates(external,zeros(2,2)),); genetics=g)
  fit = MCMC(m; hidden=[2], parameters=(extra=0.5,), priors=(extra=Uniform(),))
  h = History(m.graph,m.initial,m.window)
  # Force an empty path under both rates. The second survival cost is
  # 1.5 * (2^60 + 256), which rounds upward by 128 in Float64.
  rng = ParticleTape([0.,0.5],fill(2.0^62,2))
  run = annealed_smc(rng,fit;history=h,particles=2,sweeps=0,resample_threshold=0.)
  @test length(run.draws) == 2
  @test run.weights ≈ [0.5,0.5]
  @test run.log_normalizer ≈ -log(4.)

  # Keep the survival of the fixed susceptible neighbour. The free
  # acquisition has a large rate plus a small contribution from 1.
  pop3 = Population(DataFrame(id=1:3))
  hazard(p,pop,i,s,period) = i == 2 ? period : 2.0^60
  pair = zeros(3,3)
  pair[1,3] = 1.
  m3 = EpidemicModel(PhyloILM,SI,pop3,[:I,:S,:S],(0,1.5),
                     (infection=SourceRates(hazard,pair),); changes=[0.5], genetics=g)
  fit3 = MCMC(m3; hidden=[3])
  ref = History(m3.graph,m3.initial,m3.window)
  rng = ParticleTape(Float64[],fill(2.0^62,2))
  _,w = Pathogen._initial_particle(rng,fit3,ref,nothing,0.,LikelihoodWorkspace(m3))
  @test w ≈ -2.5

  # A custom proposal can supply its own high precision log density.
  proposal(rng,problem,p,h) = (history=h,logdensity=-3 * (big(2)^60 + 1) // 2)
  _,w = Pathogen._initial_particle(rng,fit3,ref,proposal,0.,LikelihoodWorkspace(m3))
  @test w ≈ -2.5
end
