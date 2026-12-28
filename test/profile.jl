function trial_parameter_score(work,problem,d,q)
  result = Pathogen._propose_edit(work,problem,d,d.history,q)
  return result === nothing ? nothing : result.score
end

@testset "Only accepted paths can replace the prepared rates" begin
  rng = StableRNG(1309)
  graph = DiseaseGraph(:SIS)
  initial, window = [:I,:S,:S,:S], (0.0,6.0)
  pop = Population(DataFrame(id=1:4))
  W = [0. 0.5 0.8 0.0; 0.4 0.0 0.0 0.9; 0.2 0.0 0. 0.6; 0. 0. 0. 0.]
  pcalls = Ref(0)
  function weight(p,pop,i,j,s,k)
    pcalls[] += 1
    p.range*W[j,i]*k
  end
  kernel = LocalRate(weight; parameters=:range)
  rates = (acquire=SourceRates(RateFormula(:outside),RateFormula(:beta)*kernel),
           recover=RateFormula(:gamma))
  m = EpidemicModel(ILM,graph,pop,initial,window,rates;changes=[2.0,4.0])
  p = (outside=0.4,beta=1.2,gamma=0.5,range=0.7,sensitivity=0.8)
  q = merge(p,(beta=0.8,sensitivity=0.95))
  law = VisitSchedule([(2,2.),(3,4.)];sensitivity=(i,t,p)->p.sensitivity,specificity=0.9)
  fit = MCMC(m,law,[true,false];parameters=p,
             priors=(beta=Gamma(1.,1.),range=Gamma(2.,0.4),sensitivity=Beta(8.,2.)))
  problem = fit.problem
  work = LikelihoodWorkspace(m)
  events = [Event(1,2,:acquire,1.),Event(2,3,:acquire,2.1),Event(3,1,:recover,3.),
            Event(4,2,:recover,4.2),Event(5,1,:acquire,5.)]
  path(ev) = History(graph,initial,window,ev)
  score(h,p) = replay(m,h,p;law=law,data=[true,false],priors=problem.priors)
  state(h,p) = HistoryDraw(h,p,nothing,score(h,p))
  draw = state(path(events),p)
  @test trial_parameter_score(work,problem,draw,q) ≈ score(draw.history,q)
  old = work.profile
  @test old.edits == 0
  pcalls[] = 0
  @test trial_parameter_score(work,problem,draw,q) !== nothing
  @test pcalls[] == 0
  @test trial_parameter_score(work,problem,draw,merge(p,(range=0.6,))) ≈
        score(draw.history,merge(p,(range=0.6,)))
  @test pcalls[] > 0
  # Rule out a probe using the prior before it can disturb any inputs.
  @test trial_parameter_score(work,problem,draw,merge(p,(beta=-1.,))) === nothing
  @test work.profile === old
  first = path([Event(1,2,:acquire,2.3); events[2:end]])
  later = path([Event(1,2,:acquire,2.3),events[2],Event(3,1,:recover,1.8),
                Event(4,2,:recover,3.5),Event(5,1,:acquire,5.5)])
  shorter = path([events[2],events[3],events[5]])
  # A rejected date proposal has its own scratch score.
  delta = Pathogen._edit_score!(work,problem,draw,first)
  @test delta.score ≈ score(first,p)
  @test work.profile === old
  for (k,h) in enumerate((first,later,shorter,path(events)))
    current = state(h,p)
    @test trial_parameter_score(work,problem,current,q) ≈ score(h,q)
    @test work.profile.edits == k
    fresh = Pathogen._prepare_statistics(work.profile.models,h,p)
    @test work.profile.statistics.hazard ≈ fresh.hazard
    @test work.profile.statistics.exposure ≈ fresh.exposure
  end
  @test old.history === draw.history
  @test old.plan(p) ≈ draw.score.epidemic
  newp = merge(p,(range=0.55,))
  @test Pathogen._rate_profile(work,m,state(later,newp)).edits == 0
  @test work.profile.plan(newp) ≈ score(later,newp).epidemic
  for h in (path(Event[]),path([Event(1,2,:acquire,6.)]),path(Event[]),path(events))
    @test trial_parameter_score(work,problem,state(h,p),q) ≈ score(h,q)
  end

  # The callback returns the old point despite probing another one last.
  function checkprobe(rng,f,current)
    @test isfinite(f(current))
    @test isfinite(f(0.9 .* current))
    return current
  end
  start!(rng,fit;history=draw.history)
  iterate!(rng,fit,8;moves=(ShiftEventTime(0.6),ResamplePath(),
                            UpdateParameters(checkprobe),UpdateParameters(;block=:beta)))
  for d in fit.markov_chains[1].draws
    @test d.parameters.range == p.range
    @test d.score ≈ replay(fit,d)
  end
end
@testset "Extreme scales take ordinary replay" begin
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:3))
  t = (0.,1.)
  initial = fill(:S,3)
  function fixture(rate,events,x)
    m = EpidemicModel(ILM,g,pop,initial,t,(acquire=rate,recover=0.0))
    h = History(g,initial,t,events)
    p = (x=x,)
    fit = MCMC(m;parameters=p,priors=(x=Gamma(2.,1.),),fixed_paths=h)
    score = replay(m,h,p;priors=fit.problem.priors)
    return fit.problem, HistoryDraw(h,p,nothing,score), LikelihoodWorkspace(m)
  end
  rate = RateFormula(:x)*fill(1.e308,3)
  prob,d,w = fixture(rate,Event[],1.e-309)
  @test d.score.epidemic ≈ -0.3
  q = (x=2.e-309,)
  @test trial_parameter_score(w,prob,d,q).epidemic ≈ -0.6
  @test w.profile === nothing
  @test_throws Pathogen._UnstableRates prepare_rates(prob.model,d.history)
  rate = (1.e-200*RateFormula(:x))*fill(1.e200,3)
  prob,d,w = fixture(rate,[Event(1,1,:acquire,.5)],1.)
  q = (x=1.e-200,)
  score = trial_parameter_score(w,prob,d,q)
  @test score ≈ replay(prob.model,d.history,q;priors=prob.priors)
  @test score.epidemic ≈ log(q.x)
  @test w.profile === nothing
  prob,d,w = fixture(RateFormula(:x),Event[],1.e-320)
  updated = apply_move(StableRNG(39),RateGibbs(:x),prob,d,w)
  @test updated.parameters.x ≈ rand(StableRNG(39),Gamma(2.,1/4))
  @test !Pathogen._profile_fits(Pathogen._rate_basis(prob.model),typemax(Int))
end
@testset "Keep brief exposure when the first infection moves near entry" begin
  g = DiseaseGraph(SI)
  window, initial = (0.,1.), [:S]
  m = EpidemicModel(ILM,g,Population(DataFrame(id=[1])),initial,window,
                    (infection=RateFormula(:rate),))
  path(t) = History(g,initial,window,[Event(1,1,:infection,t)])
  p = (rate=1.,)
  near = 2.0^(-55)
  old = Pathogen._build_profile(nothing,m,path(0.75),p)
  current = Pathogen._build_profile(old,m,path(near),p)
  # Subtracting the change from 0.75 gives zero in Float64.
  # A large trial rate makes that lost waiting time visible.
  @test current.edits == 0
  @test current.statistics.exposure[1] == near
  q = (rate=1/near,)
  @test current.plan(q) ≈ log(q.rate)-1
  @test current.plan(q) ≈ replay(m,path(near),q).epidemic
  @test old.plan(p) == -0.75
end

@testset "Interior edits preserve the conditioning on the first jump" begin
  g, initial, window = DiseaseGraph(:SIS), [:I,:S,:S], (0., 9.)
  pop = Population(DataFrame(id=1:3))
  rate = RateFormula(:beta) * LocalRate((p,pop,i,s,k) -> k; parameters=(), states=false)
  m = EpidemicModel(ILM, g, pop, initial, window, (acquire=rate, recover=0.5);
                    conditioning=:first_event, changes=[2.5,6.])
  p, q = (beta=0.6,), (beta=1.4,)
  h = History(g, initial, window, [Event(1,2,:acquire,1.), Event(2,1,:recover,2.),
                                   Event(3,3,:acquire,3.), Event(4,2,:recover,5.)])
  fit = MCMC(m; parameters=p, event_roster=h)
  current = HistoryDraw(h,p,nothing,replay(m,h,p))
  for (id,date,patched) in ((2,3.5,1), (3,1.8,1), (1,2.7,0), (4,6.5,0))
    w = LikelihoodWorkspace(m)
    candidate = retime(h,id,date)
    Pathogen._rate_profile(w,m,current)
    edited = Pathogen._edit_score!(w,fit.problem,current,candidate)
    @test edited.score ≈ replay(m,candidate,p)
    @test w.updates.edits == patched
    draw = HistoryDraw(candidate,p,nothing,edited.score)
    profile = Pathogen._rate_profile(w,m,draw)
    @test profile.edits == patched
    @test profile.plan(q) ≈ replay(m,candidate,q).epidemic
  end
end

@testset "A shared last jump can change pressure but ends exposure" begin
  g, init, window = DiseaseGraph(:SIS), [:S,:S], (0.,1.)
  pop, x = Population(DataFrame(id=1:2)), RateFormula(:x)
  # Person 1 first becomes eligible to transmit at the end of scoring.
  pair = LocalRate((p,pop,i,j,s,k) -> j == 2 ? 1.0 : error("after follow-up"); parameters=())
  rates = (acquire=SourceRates(x,x*pair),recover=1.0)
  p, q = (x=1.,), (x=.4,)
  for (clock,t) in ((:fixed,1.),(:first_event,.75))
    m = EpidemicModel(ILM,g,pop,init,window,rates; conditioning=clock)
    firstjump, lastjump = Event(1,2,:acquire,.25), Event(2,1,:acquire,t)
    h = History(g,init,window,[firstjump,lastjump])
    fit = MCMC(m; parameters=p, event_roster=clock === :first_event ? h : nothing)
    alt = History(g,init,window,[firstjump,Event(3,2,:recover,.5),lastjump])
    w = LikelihoodWorkspace(m)
    old = HistoryDraw(h,p,nothing,replay(m,h,p))
    next = HistoryDraw(alt,p,nothing,replay(m,alt,p))
    # Recovery removes one exit for t - .5 and halves the final jump rate.
    @test next.score.epidemic - old.score.epidemic ≈ (t-.5) - log(2.)
    @test Pathogen._edit_score!(w,fit.problem,old,alt).score ≈ next.score
    Pathogen._rate_profile(w,m,old)
    patch = Pathogen._rate_profile(w,m,next)
    @test patch.edits == 1
    @test patch.plan(q) ≈ replay(m,alt,q).epidemic
  end
end

@testset "A change within a large rate survives subtraction" begin
  g, pop = DiseaseGraph(:SIS), Population(DataFrame(id=1:2))
  p, q = (x=.1,), (x=.9,)
  hazard = 1.e16 + RateFormula(:x)
  W = [0. 1.; 0. 0.]
  for rate in (hazard, SourceRates(hazard, zeros(2,2)), SourceRates(0., hazard*W),
               SourceRates(0., FactorizedRates(2., .5*hazard)))
    m = EpidemicModel(ILM,g,pop,[:I,:S],(0.,1.),(acquire=rate,recover=0.))
    h = History(g,m.initial,m.window)
    fit = MCMC(m; fixed_paths=h, parameters=p, priors=(x=Uniform(0.,1.),))
    score = replay(m,h,p; priors=fit.problem.priors)
    @test score.epidemic == replay(m,h,q).epidemic == -1.e16
    # With a constant prior only the difference in survival remains.
    probe = UpdateParameters() do rng, target, current
      @test target([q.x]) - target(current) ≈ -(q.x-p.x)
      return current
    end
    old = HistoryDraw(h,p,nothing,score)
    next = apply_move(StableRNG(5),probe,fit.problem,old,LikelihoodWorkspace(m))
    @test next.score == score
  end
end

@testset "Relative exposure within one large pair rate" begin
  pop = Population(DataFrame(id=1:2))
  g = DiseaseGraph([:carrier,:active],[Transition(:acquire,:carrier,:active; acquisition=true)];
                   infectious=[:carrier,:active])
  direct = LocalRate((p,pop,i,j,s,k) -> Float64(s[j] === :active))
  source = LocalRate((p,pop,j,s,k) -> Float64(s[j] === :active))
  p = (baseline=1.e16,)
  for pair in (RateFormula(:baseline)+direct, FactorizedRates(1.,RateFormula(:baseline)+source))
    rate = SourceRates(1.,pair; candidates=[Int[],[1]])
    m = EpidemicModel(ILM,g,pop,[:carrier,:carrier],(0.,1.),(acquire=rate,))
    fit = MCMC(m; parameters=p,fixed_paths=Dict(2=>Event[]))
    start!(StableRNG(17),fit;history=History(g,m.initial,m.window))
    work = LikelihoodWorkspace(m)
    Pathogen._reset!(work,m)
    @test last(Pathogen._trajectory_rates!(work,m,p,1,1,true)) == [0.,1.]
    # A jump at t has density exp(-t) times extra survival exp(-(1-t)).
    # This integrates to exp(-1), the weight of staying a carrier.
    @test conditional_status(fit,first(fit.markov_chains).current,1).states[:active] ≈ .5
  end
end
