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
