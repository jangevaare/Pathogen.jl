@testset "A state has the same target before and after recording" begin
  pop = Population(DataFrame(id=1:2))
  graph = DiseaseGraph(:SIS)
  rates = (acquire=SourceRates(0.5,ones(2,2)), recover=0.5)
  tests = VisitSchedule([(1,1.0), (1,2.0)]; sensitivity=0.8, specificity=0.9)
  settings = (initial=[:S,:S], window=(0.,2.), observations=tests)
  m = ILM(pop, graph, rates; settings...)
  @test m isa EpidemicModel{ILM}
  @test EpidemicModel(pop, graph, rates; settings...) isa EpidemicModel{TNILM}
  @test EpidemicModel(pop, graph, rates; transmission=:marginal, settings...) isa EpidemicModel{ILM}
  @test_throws ArgumentError EpidemicModel(pop, graph, rates; transmission=:guess, settings...)
  rng = StableRNG(582)
  sim = simulate!(rng, Simulation(m))
  obs = observe(rng, sim)
  @test obs.law === tests
  @test replay(m,sim.state).observation == 0.
  @test_throws ArgumentError MCMC(m)
  # Here nothing is a measured category under the custom law.
  missing_report = CallbackObservation((rng,h,p) -> rand(rng) < .25 ? nothing : true,
                                       (h,data,p) -> log(data === nothing ? .25 : .75))
  silence = MCMC(m,missing_report,nothing)
  @test replay(silence,sim.state).observation == log(.25)
  @test replay(m,sim.state;law=missing_report).observation == log(.25)
  @test replay(m,sim.state;law=tests,data=obs.data) ≈ replay(m,sim.state;data=obs.data)
  @test sim.state.transmissions === nothing
  @test replay(m,sim.state;data=obs.data) ≈ replay(MCMC(obs),sim.state)
  h = History(graph,m.initial,m.window,[Event(9,2,:acquire,0.5),Event(7,1,:acquire,1.5)])
  state = EpidemicState(h)
  data = [false,true]
  fit = MCMC(m;data=data)
  score = replay(fit,state)
  @test fit.problem isa Pathogen.InferenceProblem
  @test fit.model === m
  @test fit.evidence.data === data
  @test logtarget(fit,state) == logtarget(score)
  @test score.epidemic ≈ log(0.5*1.5) - 0.5 - 2 - 0.5
  @test score.observation ≈ log(0.9*0.8)
  @test score.source == score.prior == score.genetic == 0.0
  @test score ≈ replay(m,state;data=data,incremental=true)
  start!(rng,fit;history=h)
  draw = first(first(fit.markov_chains).draws)
  @test replay(fit,draw.state) ≈ replay(fit,draw) ≈ score

  tn = TNILM(pop,graph,rates;settings...)
  z = [Transmission(EpisodeID(2,9),nothing),Transmission(EpisodeID(1,7),EpisodeID(2,9))]
  @test replay(tn,EpidemicState(h;transmissions=z);data=data).source ≈ log(2/3)
  @test_throws ArgumentError replay(m,EpidemicState(h;transmissions=z);data=data)
  @test_throws ArgumentError replay(tn,state;data=data)

  seq = GeneticData(JC69(0.1),[SequenceSample(1,1,1.75,DNASeq("A")),
                             SequenceSample(2,2,1.75,DNASeq("G"))])
  phy = PhyloILM(pop,graph,rates;genetics=seq,settings...)
  st = EpidemicState(h;transmissions=z)
  @test isfinite(replay(MCMC(phy; data=data), st).genetic)
  @test replay(phy,st;data=data).genetic ≈ log((1-exp(-0.05))/16)
end

@testset "Bind observations once and replicate them from a fitted explanation" begin
  pop = Population(DataFrame(id=1:2))
  risks = (acquire=SourceRates(0.5,ones(2,2)), recover=0.5)
  tests = VisitSchedule([(1,1.0), (1,2.0)]; sensitivity=1., specificity=1.)
  model = PhyloILM(pop,:SIS,risks; initial=[:S,:S],window=(0.,2.),
                   genetics=GeneticData(JC69(0.1)),observations=tests)
  h = History(model.graph,model.initial,model.window,
              [Event(9,2,:acquire,0.5),Event(7,1,:acquire,1.5)])
  z = [Transmission(EpisodeID(2,9),nothing),Transmission(EpisodeID(1,7),EpisodeID(2,9))]
  s = EpidemicState(h;transmissions=z)
  bases = [SequenceSample(11,1,1.75,DNASeq("A")), SequenceSample(22,2,1.75,DNASeq("G"))]
  data = [false,true]
  fit = MCMC(model;data=data,samples=bases)
  @test fit.model === model && isempty(model.genetics.samples)
  @test fit.evidence.samples == bases && fit.evidence.data === data
  @test fit.evidence.samples === fit.problem.model.genetics.samples
  rng = StableRNG(580)
  start!(rng,fit,s)
  draw = first(fit.markov_chains).current
  @test draw.score ≈ replay(model,s;data=data,samples=bases)
  @test draw.score.genetic ≈ log(-expm1(-0.05)/16)
  @test first(genealogy(fit,draw)).episodes == first(genealogy(model,h,z;samples=bases)).episodes
  replicated = observe(rng,fit,draw)
  @test replicated.law === tests && replicated.data == data
  @test replicated.model === fit.model && !(:parameters in propertynames(replicated))
  dates = [SequenceSample(r.id,r.individual,r.time) for r in bases]
  other = observe(rng,fit,s,dates;seq_len=3,sequence_type=DNASeq)
  @test all(r -> length(r.sequence) == 3,other.samples)
  @test isfinite(replay(MCMC(replicated;samples=other.samples),s).genetic)
  @test replay(fit,s) ≈ draw.score
  @test_throws ArgumentError MCMC(model;data=data)
  @test_throws ArgumentError MCMC(model;data=data,samples=dates)
  @test_throws ArgumentError MCMC(fit.problem.model;data=data,samples=bases)
  @test_throws ArgumentError MCMC(TNILM(pop,:SIS,risks;initial=model.initial,
                                    window=model.window);samples=bases)
end

@testset "Course tie ordering belongs to the scoring model" begin
  g = DiseaseGraph(SIR)
  other = DiseaseGraph(reverse(g.states),reverse(g.transitions);infectious=[:I])
  rates = (infection=SourceRates(1.,fill(4.,2,2)),removal=1.)
  pop = Population(DataFrame(id=1:2))
  m = ILM(pop,g,rates;initial=[:I,:S],window=(0.,2.),conditioning=:first_event)
  events = [Event(3,1,:removal,1.),Event(2,2,:infection,1.)]
  path = graph -> History(graph,m.initial,m.window,events;ties=:course)
  @test replay(m,path(g)).epidemic ≈ log(5/6)
  @test replay(m,path(g)) ≈ replay(m,path(other))
  @test source_probabilities(m,path(other))[EpisodeID(2,2)][EpisodeID(1,0)] ≈ 4/5
  events[1] = Event(3,1,:removal,1.5)
  @test replay(m,path(g)) ≈ replay(m,path(other))
end

@testset "Replay checks the roster before indexing constrained paths" begin
  m = TNILM(Population(DataFrame(id=1:2)), SI, (infection=SourceRates(1.,ones(2,2)),);
            initial=[:I,:S],window=(0.,2.))
  fit = MCMC(m; constraints=[EventWindow(2,:infection,1.)])
  short = EpidemicState(History(m.graph,[:I],m.window); transmissions=Transmission[])
  @test_throws ArgumentError replay(fit,short)
  @test_throws ArgumentError logtarget(fit,short; integrate_sources=:all)
  @test_throws ArgumentError replay(fit,Simulation(m).state)
  # With the right roster a missing event really does have zero support.
  missing_event = EpidemicState(History(m.graph,m.initial,m.window); transmissions=Transmission[])
  @test logtarget(fit,missing_event) == -Inf
  @test logtarget(fit,missing_event; integrate_sources=:all) == -Inf
end
