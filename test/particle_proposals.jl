struct ParticleTape <: AbstractRNG
  uniforms::Vector{Float64}
  waiting::Vector{Float64}
end
ParticleTape(u) = ParticleTape(u,Float64[])
Random.rand(rng::ParticleTape) = popfirst!(rng.uniforms)
Random.randexp(rng::ParticleTape) = popfirst!(rng.waiting)
Random.rand(rng::ParticleTape,d::Uniform) = minimum(d) + rand(rng)*(maximum(d)-minimum(d))

@testset "Weight the actual parent proposal before adding sequences" begin
  fit, h, outside, from_a = powered_fixture()
  work = LikelihoodWorkspace(fit.problem.model)
  @test_throws ArgumentError Pathogen._particle_template(fit,nothing)
  for (mix,q) in ((0.,1/3),(0.5,5/12),(1.,1/2)), (u,z,prob) in
      ((0.1,outside,1/3),(0.9,from_a,2/3))
    draw,w = Pathogen._initial_particle(ParticleTape([u]),fit,h,nothing,mix,work)
    @test draw.sources == z
    @test draw.score ≈ replay(fit,draw)
    @test exp(w-draw.score.epidemic) ≈ prob / (z == outside ? q : 1-q)
  end
  start!(StableRNG(12),fit;history=h,sources=from_a)
  @test Pathogen._particle_template(fit,nothing).events == h.events
  @test_throws ArgumentError Pathogen._particle_template(fit,retime(h,42,1.6))
end

@testset "A constrained path changes the density of a fixed neighbour" begin
  # 2 is required to acquire between days 0.5 and 2. The time is
  # uniform in the proposal. 3 acquires at 2.5 and is fixed.
  pop = Population(DataFrame(id=1:3))
  pair = [0. 1. 1.; 0. 0. 2.; 0. 0. 0.]
  g = GeneticData(JC69(0.1),[SequenceSample(1,1,0.5,DNASeq("A"))])
  m = EpidemicModel(PhyloILM,SI,pop,[:I,:S,:S],(0,4),
                    (infection=SourceRates(0.5,pair),); genetics=g)
  reference = History(m.graph,m.initial,m.window,[Event(1,3,:infection,2.5)])
  fit = MCMC(m;hidden=[2],constraints=[EventWindow(2,:infection,0.5,2.)])
  work = LikelihoodWorkspace(m)
  d,w = Pathogen._initial_particle(ParticleTape([0.25,0.1,0.1]),fit,reference,nothing,0.,work)
  t = 0.5 + 0.25*1.5
  @test [e.time for e in d.history] == [t,2.5]
  @test d.score.epidemic ≈ log(1.5*3.5)-1.5t-1.5*2.5-2(2.5-t)
  @test w ≈ d.score.epidemic + log(1.5)
  @test d.score.genetic ≈ -log(4.)
  @test d.score ≈ replay(fit,d)
  @test first(d.history).id != first(reference).id
  other = (rng,problem,p,reference) -> (history=retime(d.history,1,3.),logdensity=0.)
  @test_throws ArgumentError Pathogen._initial_particle(StableRNG(1),fit,reference,other,0.,work)
end

function particle_sis(windows; conditioning=:fixed)
  pop = Population(DataFrame(id=[1]))
  g = GeneticData(JC69(0.1),[SequenceSample(1,1,3.5,DNASeq("A"))])
  external = (p,pop,i,s,period) -> period == 1 ? 0.5 : 1.5
  m = EpidemicModel(PhyloILM,DiseaseGraph(:SIS),pop,[:S],(0,4),
                    (acquire=SourceRates(external,zeros(1,1)),recover=1.);
                    changes=[2.],genetics=g,conditioning=conditioning)
  return MCMC(m;constraints=windows)
end

@testset "A continuous return to susceptibility between pinned acquisitions" begin
  w = [EventWindow(1,:acquire,1.),EventWindow(1,:acquire,3.;occurrence=2)]
  fit = particle_sis(w)
  work = LikelihoodWorkspace(fit.problem.model)
  rng = ParticleTape(fill(0.1,3),[0.5,3.])
  d,weight = Pathogen._initial_particle(rng,fit,nothing,nothing,0.,work)
  @test [e.time for e in d.history] == [1.,1.5,3.]
  @test weight ≈ log(0.5*1.5) - 0.5*1.5 - 1.5
  @test d.score.epidemic ≈ weight-1.5
  @test d.score ≈ replay(fit,d)
  # If still infectious on day 3 the second acquisition is impossible.
  dead = ParticleTape(Float64[],[3.,3.])
  @test Pathogen._initial_particle(dead,fit,nothing,nothing,0.,work) === nothing

  # Two overlapping windows describe distinct ordered occurrences.
  # Swapping their draws is a failed proposal even if both dates fit.
  overlap = particle_sis([EventWindow(1,:acquire,0.,4.),
                          EventWindow(1,:acquire,0.,4.;occurrence=2)])
  rng = ParticleTape([0.75,0.25],Float64[])
  @test Pathogen._partial_dates(rng,work,overlap.problem,NamedTuple(),nothing) === nothing

  # Pin only the second acquisition. The first is now a free jump.
  second = particle_sis([w[2]])
  rng = ParticleTape(fill(0.1,4),[0.25,0.5,3.])
  d2,weight2 = Pathogen._initial_particle(rng,second,nothing,nothing,0.,work)
  @test [e.time for e in d2.history] == [0.5,1.,3.]
  @test weight2 ≈ log(1.5)-2
  @test d2.score.epidemic-weight2 ≈ log(0.5)-1.75

  # Legacy graph proposals leave the ordered transition marks fixed.
  legacy = particle_sis(w;conditioning=:legacy)
  r = Pathogen._legacy_dates(ParticleTape([0.5]),legacy.problem,d.history)
  @test [e.time for e in r.history] == [1.,2.,3.]
  @test r.logdensity ≈ -log(4)
  @test Pathogen._legacy_dates(ParticleTape([0.1]),legacy.problem,d.history) === nothing
end

function particle_course(width)
  pop = Population(DataFrame(id=1:2))
  seq = Union{Nothing,RNASeq}[RNASeq("A"),nothing]
  obs = EventObservations{SI}([2.,NaN],seq)
  unit(p,pop,i) = 1.
  rf = RiskFunctions{SI}(unit,unit,(p,pop,i,j) -> 0.,unit)
  none = UnivariateDistribution[]
  priors = RiskPriors{SI}(none,none,none,none)
  return MCMC(obs,EventExtents{SI}(width),pop,rf,priors,JC69,
              UnivariateDistribution[Uniform(0.25,4.)])
end

@testset "Reports define the proposed one-pass dates" begin
  for width in (2.,0.)
    fit = particle_course(width)
    d,w = Pathogen._initial_particle(StableRNG(589),fit,nothing,nothing,0.,nothing)
    @test d.score.epidemic ≈ -log(2.)
    @test d.score.genetic ≈ -log(4.)
    @test w ≈ (width == 0 ? -log(2.) : 0.)
    @test d.score ≈ replay(fit,d)
  end
  @test_throws ArgumentError Pathogen._particle_template(particle_course(Inf),nothing)
end

@testset "One-pass latency ties and a pinned removal" begin
  pop = Population(DataFrame(id=[1]))
  unit(p,pop,i) = 1.
  rf = RiskFunctions{SEIR}(unit,unit,(p,pop,i,j) -> 0.,unit,unit,unit)
  none = UnivariateDistribution[]
  priors = RiskPriors{SEIR}(none,none,none,none,none,none)
  for (removal,expected) in ((7.,0.25),(5.,0.5))
    obs = EventObservations{SEIR}([5.],[removal],Union{Nothing,RNASeq}[RNASeq("C")])
    fit = MCMC(obs,EventExtents{SEIR}(0.,2.,4.),pop,rf,priors,JC69,
               UnivariateDistribution[Uniform(0.1,2.)])
    events,logq = Pathogen._reported_dates(StableRNG(30),fit)
    @test events.infection == events.exposure
    @test 5 <= events.removal[1] <= removal
    @test exp(logq) ≈ expected
    state,w = Pathogen._initial_particle(StableRNG(31),fit,nothing,nothing,0.,nothing)
    @test state.score ≈ replay(fit,state)
    @test w ≈ state.score.epidemic - logq
  end
end

@testset "Observed ties in the legacy graph stay in roster order" begin
  pop = Population(DataFrame(id=1:3))
  g = GeneticData(JC69(0.1),[SequenceSample(1,1,3.,DNASeq("A"))])
  m = EpidemicModel(PhyloILM,SI,pop,fill(:S,3),(0,4),
                    (infection=SourceRates(1.,zeros(3,3)),); conditioning=:legacy, genetics=g)
  fit = MCMC(m;hidden=[3],constraints=[EventWindow(3,:infection,1.5,2.5)])
  h = History(m.graph,m.initial,m.window,[Event(i,i,:infection,t)
              for (i,t) in ((2,1.),(1,1.),(3,2.))]; ties=:course)
  @test Pathogen._particle_template(fit,h) === h
  d,w = Pathogen._initial_particle(ParticleTape([0.25,0.2,0.2,0.2]),fit,h,
                                    nothing,0.,LikelihoodWorkspace(m))
  @test [(e.individual,e.time) for e in d.history] == [(1,1.),(2,1.),(3,1.75)]
  @test w ≈ -log(3.) - 0.75
  @test d.score ≈ replay(fit,d)
end

@testset "Count an unsupported substitution rate as a failed particle" begin
  fit = particle_course(0.)
  fit.substitution_model_prior[1] = Uniform(-1.,1.)
  # First particle has a negative rate. Second has a positive rate and
  # one possible parent. Include both attempts in the normalizer.
  rng = ParticleTape([0.1,0.75,0.25])
  run = annealed_smc(rng,fit;particles=2,sweeps=0,resample_threshold=0)
  @test run.ancestors == [2]
  @test run.draws[1].parameters.substitution.λ == 0.5
  @test run.log_normalizer ≈ -log(16.)
end

@testset "A negative rate variable has zero initial particle weight" begin
  pop = Population(DataFrame(id=[1]))
  genetics = GeneticData(JC69(.2),[SequenceSample(1,1,1.,DNASeq("A"))])
  m = PhyloILM(pop,SI,(infection=SourceRates(RateFormula(:beta),zeros(1,1)),);
               initial=[:I],window=(0.,1.),genetics=genetics)
  fit = MCMC(m;parameters=(beta=.5,),priors=(beta=Uniform(-1.,1.),),hidden=Int[])
  h = History(m.graph,m.initial,m.window)
  run = annealed_smc(ParticleTape([.25,.75]),fit;history=h,particles=2,sweeps=0,
                     powers=(0.,1.),resample_threshold=0.)
  @test run.ancestors == [2]
  @test run.draws[1].parameters.beta == .5
  @test run.log_normalizer ≈ -log(8.)
end
