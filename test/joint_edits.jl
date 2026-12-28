@testset "A change of direction, dates and clock is scored as a unit" begin
  pop = Population(DataFrame(id=1:4))
  tests = VisitSchedule([(2,1.5)]; sensitivity=0.8, specificity=0.9)
  samples = [SequenceSample(11,2,3.25,DNASeq("AC")), SequenceSample(14,3,3.5,DNASeq("AG"))]
  model = PhyloILM(pop, DiseaseGraph(:SIS), (acquire=SourceRates(0.2,ones(4,4)),recover=0.2);
                   initial=[:I,:S,:S,:S], window=(0,4), observations=tests,
                   genetics=GeneticData(p -> JC69(p.clock),samples))
  h = History(model.graph,model.initial,model.window,[Event(9,2,:acquire,1.),Event(6,3,:acquire,2.)])
  g, a, b = EpisodeID(1,0), EpisodeID(2,9), EpisodeID(3,6)
  links = [Transmission(a,g),Transmission(b,a)]
  fit = MCMC(model;data=[true],parameters=(clock=.25,fixed=2.,flag=NaN),priors=(clock=Uniform(.01,1.),),
             fixed_paths=Dict(1=>Event[],4=>Event[]))
  rng = StableRNG(8891)
  start!(rng,fit;history=h,sources=links)
  mc = first(fit.markov_chains)
  saved, current = first(mc.draws), mc.current
  work = LikelihoodWorkspace(model)
  problem = fit.problem
  trial(d, changes) = Pathogen._joint_edit(work,problem,d,changes)
  dates = (Pathogen.Retime(9,2.),Pathogen.Retime(6,1.))
  parents = (Pathogen.Reattach(a,b),Pathogen.Reattach(b,g))
  change = (dates...,parents...,Pathogen.SetParameter(:clock,.3))
  @test trial(current,(dates[1],)) === nothing  # tied
  @test trial(current,dates) === nothing       # parent not infectious
  @test trial(current,parents) === nothing
  for edit in change
    @test trial(current,(change...,edit)) === nothing
  end
  @test trial(current,(Pathogen.SetParameter(:fixed,3.),)) === nothing
  @test trial(current,(Pathogen.SetParameter(:flag,-NaN),)) === nothing
  integer, _ = trial(current,(Pathogen.SetParameter(:clock,1),))
  @test integer.parameters.clock === 1.0
  @test typeof(integer) === typeof(current)
  @test integer.score ≈ replay(fit,integer)
  rejected = Pathogen._accept_edit(rng,work,problem,current,change,-Inf)
  @test rejected === current && work.outcome === :rejected
  @test saved.score ≈ replay(fit,current)
  @test saved.history.events == h.events && saved.sources == links
  proposed, ratio = trial(current,change)
  @test proposed.score ≈ replay(fit,proposed.state)
  @test proposed.score.observation ≈ log(.1)
  # Both histories split at time 2. The two sites give one match and
  # one mismatch at a distance of (3.25 - 2) + (3.5 - 2) days.
  sites(x) = log1p(3 * exp(-2.75*x)) + log(-expm1(-2.75*x)) - 2 * log(16.)
  @test proposed.score.genetic ≈ sites(.3)
  @test ratio ≈ log(.1/.8) + sites(.3) - sites(.25)
  @test ratio ≈ logtarget(fit,proposed.state) - logtarget(current.score)
  inverse = (Pathogen.Retime(9,1.),Pathogen.Retime(6,2.),Pathogen.Reattach(a,g),
             Pathogen.Reattach(b,a),Pathogen.SetParameter(:clock,.25))
  previous, back = trial(proposed,inverse)
  @test previous.score ≈ replay(fit,current)
  @test previous.history.events == h.events && previous.sources == links
  @test back ≈ -ratio
  @test trial(current,(Pathogen.ReplacePath(2,Event[]),Pathogen.Reattach(b,g))) === nothing
  @test trial(current,(Pathogen.ReplacePath(4,[Event(70,4,:acquire,3.)]),
                       Pathogen.Reattach(EpisodeID(4,70),g))) === nothing
end

@testset "Replacing a path rechecks all incident links" begin
  m = TNILM(Population(DataFrame(id=1:4)),DiseaseGraph(:SIS),
            (acquire=SourceRates(0.,ones(4,4)),recover=0.5);
            initial=[:I,:S,:S,:S],window=(0.,4.))
  events = [Event(5,2,:acquire,1.), Event(6,2,:recover,3.)]
  h = History(m.graph,m.initial,m.window,[events; Event(8,3,:acquire,2.)])
  fit = MCMC(m;fixed_paths=Dict(1=>Event[],3=>events_for(h,3),4=>Event[]),constraints=[EventWindow(3,:acquire,2.)])
  g, a, b = EpisodeID(1,0),EpisodeID(2,5),EpisodeID(3,8)
  start!(StableRNG(98),fit;history=h,sources=[Transmission(a,g),Transmission(b,a)])
  current = first(fit.markov_chains).current
  work = LikelihoodWorkspace(m)
  trial(d, changes) = Pathogen._joint_edit(work,fit.problem,d,changes)
  delete_a = Pathogen.ReplacePath(2,Event[])
  @test trial(current,(delete_a,delete_a,Pathogen.Reattach(b,g))) === nothing
  @test trial(current,(delete_a,)) === nothing
  @test trial(current,(Pathogen.Retime(8,2.5),)) === nothing
  without, ratio = trial(current,(delete_a,Pathogen.Reattach(b,g)))
  @test without.score ≈ replay(fit,without)
  @test without.sources == [Transmission(b,g)]
  @test length(without.history) == 1
  @test ratio ≈ logtarget(without.score) - logtarget(current.score)
  restored, undo = trial(without,(Pathogen.ReplacePath(2,events),Pathogen.Reattach(a,g),
                                  Pathogen.Reattach(b,a)))
  @test restored.history.events == h.events
  @test Set(restored.sources) == Set(current.sources)
  @test restored.score ≈ replay(fit,current)
  @test undo ≈ -ratio
end

@testset "Marginal and retained parent terms under the same risk edit" begin
  m = TNILM(Population(DataFrame(id=1:2)),SI,
            (infection=SourceRates(RateFormula(:spark),ones(2,2)),);
            initial=[:I,:S],window=(0.,2.),observations=VisitSchedule([(2,1.5)]))
  h = History(m.graph,m.initial,m.window,[Event(9,2,:infection,1.)])
  fit = MCMC(m;parameters=(spark=.5,),priors=(spark=Exponential(1.),),fixed_paths=h,data=[true])
  z = [Transmission(EpisodeID(2,9),nothing)]
  start!(StableRNG(2),fit;history=h,sources=z)
  d = first(fit.markov_chains).current
  work = LikelihoodWorkspace(m)
  q = (spark=1.,)
  marginal = Pathogen._propose_edit(work,fit.problem,d,d.history,q)
  retained = Pathogen._propose_edit(work,fit.problem,d,d.history,q,d.sources)
  delta = log(2. / 1.5) - .5
  @test marginal.epidemic ≈ retained.epidemic ≈ delta
  @test marginal.score.source == 0
  @test retained.score ≈ replay(fit,EpidemicState(h,z,q))
  @test Pathogen._target_difference(fit.problem,marginal,d.score;
          include_sources=false,include_prior=false) ≈ delta
  @test Pathogen._target_difference(fit.problem,retained,d.score) ≈ delta - .5 + log(1.5)
end
