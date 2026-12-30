@testset "Bound dates and durations describe different evidence" begin
  people = Population(DataFrame(name=["A", "B"]))
  process = SEIR(0.2, 0.5, 0.3)
  model = ILM(people, process; initial=[:S, :S], window=(0, 18))
  rules = [EventWindow(1, :E => :I, 8, 10),
           DurationConstraint(1, :S => :E, :E => :I, 2, 4),
           EventOccurrence(2, :S => :E, false)]
  problem = InferenceProblem(model; constraints=rules)
  path(a, b) = History(model, [Event(1, :S => :E, a), Event(1, :E => :I, b)])
  @test isfinite(logtarget(problem, EpidemicState(path(4, 8))))
  @test logtarget(problem, EpidemicState(path(4, 10))) == -Inf
  rebound = InferenceProblem(model; constraints=problem.constraints)
  @test rebound.case_reports === nothing
  @test logtarget(rebound, EpidemicState(path(4, 10))) == -Inf
  @test logtarget(problem, EpidemicState(path(7, 8))) == -Inf
  @test Pathogen._conditional_time_bounds(problem, path(4, 8), first(path(4, 8))) == (4, 6)
  @test_throws ArgumentError InferenceProblem(model; constraints=rules,
    fixed_paths=Dict(2 => [Event(2, :S => :E, 1.5)]))
  @test_throws ArgumentError InferenceProblem(model; constraints=[rules;
    EventOccurrence(2, :S => :E, true)])
  @test_throws ArgumentError InferenceProblem(model; constraints=[rules;
    EventWindow(1, :S => :E, 2.0)])
  @test model_capabilities(problem).exact_status_people == 0
  @test isfinite(logtarget(InferenceProblem(model), EpidemicState(History(model))))
end

@testset "Count all causes and individual causes independently" begin
  process = DiseaseProcess(:S, :I; infectious=[:I])
  process[:S, :I, :community] = Acquisition(1)
  process[:S, :I, :household] = Acquisition(2)
  process[:I, :S] = 1.0
  model = ILM(Population(DataFrame(id=[1])), process; initial=[:S], window=(0,5))
  rules = [EventWindow(1, AllCauses(:S, :I), 3; occurrence=2),
           EventWindow(1, (:S, :I, :household), 2.5, 3.5),
           EventOccurrence(1, AllCauses(:S, :I), false; occurrence=3)]
  problem = InferenceProblem(model; constraints=rules)
  events = [Event(1, (:S, :I, :community), 1), Event(1, :I => :S, 2),
            Event(1, (:S, :I, :household), 3)]
  h = History(model,events)
  @test isfinite(logtarget(problem,EpidemicState(h)))
  @test Pathogen._event_time_bounds(problem,h,first(h)) == h.window
  @test Pathogen._event_time_bounds(problem,h,last(h.events)) == (3.,3.)
  @test logtarget(problem, EpidemicState(History(model,
    [events; Event(1, :I => :S, 4); Event(1, (:S, :I, :community), 4.5)]))) == -Inf
  fit = infer(MersenneTwister(15), problem; chains=1, sweeps=8, warmup=0)
  for draw in only(fit.markov_chains).draws
    episodes = collect(acquisitions(draw.state.history))
    @test length(episodes) == 2
    @test episodes[2].time == 3.0
    @test transition(model.graph, episodes[2].transition).cause === :household
  end
end

@testset "A zero latent period contributes one free date and one proposal density" begin
  people = Population(DataFrame(name=["A", "B"]))
  model = ILM(people, SEIR(0.2, 0.5, 0.3); initial=[:S, :S], window=(0,18),
              conditioning=:first_event)
  cases = CaseReports([10.0, nothing]; delay=(0,2), latency=(0,0),
                      removals=[15.0, nothing], removal_delay=(0,1))
  problem = InferenceProblem(model; constraints=cases)
  cases.onsets[1] = 9.
  @test problem.case_reports.onsets[1] == 10.
  @test problem.case_reports.removals[1] == 15.
  rebound = InferenceProblem(model; constraints=problem.constraints)
  @test rebound.case_reports.onsets[1] == 10.
  @test only(rebound.constraints.durations).upper == 0.
  rng = MersenneTwister(17)
  proposal = Pathogen._case_proposal(rng, problem)
  @test proposal.logdensity ≈ -log(2.0)
  @test proposal.history.events[1].time == proposal.history.events[2].time
  fit = infer(rng, problem; chains=1, sweeps=30, warmup=0)
  draws = only(fit.markov_chains).draws
  @test length(unique(first(d.state.history).time for d in draws)) > 1
  for draw in draws
    exposure, onset, removal = draw.state.history.events
    @test 8 <= exposure.time == onset.time <= 10
    @test 14 <= removal.time <= 15
    @test logtarget(problem, draw.state) ≈ sum(draw.components)
  end
  @test_throws ArgumentError InferenceProblem(model; constraints=CaseReports([10, missing]))
  absent = InferenceProblem(model; constraints=CaseReports([nothing, nothing]))
  @test logtarget(absent, EpidemicState(History(model))) == 0.0
end

@testset "Report bounds follow the roster for irregular inspections" begin
  population = Population(DataFrame(id=1:3))
  delay = [(0,3), (0,4), (0,0)]
  reports = CaseReports([8,12,nothing]; delay)
  delay[1] = (0,0)
  @test reports.delay == [(0.,3.), (0.,4.), (0.,0.)]
  @test CaseReports([8,12]; delay=[0,3]).delay === (0.,3.)
  @test CaseReports([8,12]; delay=(0,3)).delay === (0.,3.)
  @test_throws DimensionMismatch CaseReports([8,12]; delay=[(0,3)])
  @test_throws DimensionMismatch CaseReports([8,12]; removal_delay=[(0,1)])
  @test_throws ArgumentError CaseReports([8,12]; delay=[(0,3), (5,4)])
  @test_throws ArgumentError CaseReports([8,12]; delay=Any[(0,3), 4])
  @test_throws ArgumentError CaseReports([8,12]; removal_delay=[(0,3), (1,Inf)])

  risk = SourceRates(0.2,[0. 0.1 0.1; 0.1 0. 0.1; 0.1 0.1 0.])
  model = ILM(population, SI(risk); initial=fill(:S,3), window=(0,14))
  p = InferenceProblem(model; constraints=reports)
  reports.delay[1] = (0.,0.)
  @test p.case_reports.delay[1] == (0.,3.)
  @test model_capabilities(p).case_sweep
  function score(a, b)
    h = History(model,[Event(1,:S=>:I,a), Event(2,:S=>:I,b)])
    return logtarget(p,EpidemicState(h))
  end
  @test isfinite(score(5,12))
  @test isfinite(score(6,8))
  @test score(4.9,11) == -Inf
  @test score(6,7.9) == -Inf
  @test score(8.1,11) == -Inf
  @test score(6,12.1) == -Inf
  for strategy in (:case_pass, :case_sources)
    plan = sampling_plan(p, InfectionDate(2); strategy)
    fit = infer(StableRNG(598), p, plan; chains=1, warmup=2, sweeps=10)
    for draw in only(fit.markov_chains).draws
      h = draw.state.history
      @test 5 <= only(events_for(h,1)).time <= 8
      @test 8 <= only(events_for(h,2)).time <= 12
      @test sum(draw.components) ≈ logtarget(p,draw.state)
    end
  end

  m = ILM(population, SIR(0.2,0.1); initial=fill(:S,3), window=(0,18))
  both = CaseReports([8,12,nothing]; delay=p.case_reports.delay,
                     removals=[10,16,nothing], removal_delay=[(0,5),(1,2),(0,0)])
  problem = InferenceProblem(m; constraints=both)
  fit = infer(StableRNG(798), problem, recommend(problem); chains=1, warmup=2, sweeps=10)
  for draw in only(fit.markov_chains).draws
    h = draw.state.history
    a, b = collect(events_for(h,1))
    c, d = collect(events_for(h,2))
    @test 5 <= a.time <= 8 <= b.time <= 10  # cannot leave before the report
    @test 8 <= c.time <= 12 < 14 <= d.time <= 15
    @test isempty(collect(events_for(h,3)))
    @test sum(draw.components) ≈ logtarget(problem,draw.state)
  end
end

@testset "SIR conditional updates depend on the process and the records" begin
  people = Population(DataFrame(name=["A", "B"]))
  process = DiseaseProcess(:immune, :infectious, :at_risk; infectious=[:infectious])
  process[:infectious, :immune] = 0.5
  process[:at_risk, :infectious] = Acquisition(SourceRates(0.1, [0.0 1.0; 0.4 0.0]))
  cases = CaseReports([nothing, 4.0]; delay=(0,2), removals=[6.0, nothing], removal_delay=(0,1))
  for family in (ILM, TNILM), conditioning in (:fixed, :first_event)
    model = family(people, process; initial=[:infectious, :at_risk], window=(0,8),
                   conditioning=conditioning)
    problem = InferenceProblem(model; constraints=cases)
    @test model_capabilities(problem).exact_sir_dates
    plan = recommend(problem)
    @test plan.strategy == :sir
    @test plan.path_attempts == 0
    fit = infer(MersenneTwister(57), problem, plan; chains=1, warmup=0, sweeps=6)
    for draw in only(fit.markov_chains).draws
      acquisition, removal = draw.state.history.events
      @test 2 <= acquisition.time <= 4
      @test 5 <= removal.time <= 6
      @test logtarget(problem, draw.state) ≈ sum(draw.components)
    end
  end
end

@testset "Sample timing is independent of epidemic conditioning" begin
  samples = [SequenceSample(1, 1, 7.0, Pathogen.RNASeq("A"))]
  people = Population(DataFrame(name=["A"]))
  disease = SIR(SourceRates(0.5, zeros(1,1)), 0.2)
  for conditioning in (:fixed, :first_event)
    model = PhyloILM(people, disease; initial=[:S], window=(0,8), conditioning=conditioning,
                     genetics=GeneticData(Pathogen.JC69(0.1), samples; root=:first_jump_reports))
    path = History(model, [Event(1, :S => :I, 1), Event(1, :I => :R, 4)])
    links = [Transmission(EpisodeID(1,1), nothing)]
    tree = only(genealogy(model, path, links))
    @test tree.root == 1.0
    @test tree.episodes[1] == EpisodeID(1, 1)
  end
end

@testset "A prohibition alone is evidence at binding and initialization" begin
  model = ILM(Population(DataFrame(id=[1])), SI(50.); initial=[:S], window=(0,1))
  problem = InferenceProblem(model; constraints=[EventOccurrence(1,:S=>:I,false)])
  @test !isempty(problem.constraints)
  infected = EpidemicState(History(model,[Event(1,:S=>:I,0.5)]))
  for rules in (problem.constraints, collect(problem.constraints))
    rebound = InferenceProblem(model; constraints=rules)
    @test logtarget(rebound,infected) == -Inf
  end
  fit = MCMC(problem)
  start!(MersenneTwister(1),fit;attempts=2)
  @test isempty(only(fit.markov_chains).current.history.events)
end

@testset "Exposure precedes simultaneous onset in either declaration order" begin
  pop = Population(DataFrame(id=[1]))
  reversed = DiseaseProcess(:S,:E,:I; infectious=[:I])
  reversed[:E,:I] = 0.4
  reversed[:S,:E] = Acquisition(0.3)
  for disease in (SEI(0.3,0.4), reversed)
    m = ILM(pop,disease;initial=[:S],window=(0.,3.),conditioning=:first_event)
    p = InferenceProblem(m;constraints=CaseReports([2.]; latency=(0,0)))
    proposal = Pathogen._case_proposal(MersenneTwister(1), p)
    @test proposal !== nothing
    proposal === nothing && continue
    h = proposal.history
    @test first(h) == only(acquisitions(h))
    @test proposal.logdensity == 0.0
    @test isfinite(logtarget(p,EpidemicState(h)))
    rules = [EventWindow(1,:E=>:I,1.,3.), DurationConstraint(1,:S=>:E,:E=>:I,0.)]
    roster = InferenceProblem(m; event_roster=h, constraints=rules)
    sample = Pathogen._fixed_membership_dates(MersenneTwister(5),roster,h)
    @test sample.logdensity ≈ -log(2.)
    @test first(sample.history).time == last(sample.history.events).time
    @test isfinite(logtarget(roster,EpidemicState(sample.history)))
  end
end

@testset "Only the evidence can fix a person's history" begin
  m = ILM(Population(DataFrame(id=1:2)), SIS(0.5,0.5); initial=[:S,:S],window=(0,2))
  history = History(m,[Event(2,:S=>:I,0.4)])
  moved = EpidemicState(retime(history,1,0.8))
  @test_throws MethodError InferenceProblem(m;hidden=[1])
  p = InferenceProblem(m;fixed_paths=Dict(2=>history.events))
  fit = MCMC(p)
  @test logtarget(p,moved) == logtarget(fit,moved) == -Inf
  start!(MersenneTwister(1),fit;history)
  @test logtarget(p,moved) == logtarget(fit,moved) == -Inf
  @test_throws ArgumentError start!(MersenneTwister(2),fit; history=moved.history)
end

@testset "Two acquisition dates are known, their assignment is not" begin
  pop = Population(DataFrame(name=["A","B","C"]))
  contacts = [0. 99. 0.; 99. 0. 0.; 1. 1. 0.]
  disease = SI(SourceRates(0.,contacts))
  model(family) = family(pop,disease; initial=[:S,:S,:I],window=(0.,3.))
  dates = Pathogen.UnorderedCaseDates([2,1],[2.,1.])
  fixed_paths = Dict(3=>Event[])
  p = InferenceProblem(model(ILM); constraints=dates,fixed_paths)
  q = InferenceProblem(model(TNILM); constraints=collect(p.constraints),fixed_paths)
  dates.dates[1] = 0.5
  @test q.constraints.unordered.dates == p.constraints.unordered.dates == [1.,2.]
  @test_throws ArgumentError Pathogen.UnorderedCaseDates([1,2],[1.,1.])
  @test_throws ArgumentError InferenceProblem(model(ILM);
    constraints=Pathogen.UnorderedCaseDates([1,3],[1.,2.]))
  @test_throws ArgumentError InferenceProblem(model(ILM);
    constraints=Pathogen.UnorderedCaseDates([1,2],[0.,2.]))
  @test_throws ArgumentError InferenceProblem(model(ILM);
    constraints=p.constraints,fixed_paths=Dict(1=>Event[]))
  rng = MersenneTwister(612)
  joint, marginal = Float64[], Float64[]
  for (i,j) in ((1,2),(2,1))
    h = History(p.model,[Event(i,:S=>:I,1.),Event(j,:S=>:I,2.)])
    @test logtarget(p,EpidemicState(retime(h,1,1.5))) == -Inf
    @test logtarget(p,EpidemicState(History(p.model,[first(h)]))) == -Inf
    a, b, c = EpisodeID(i,1), EpisodeID(j,2), EpisodeID(3,0)
    for parent in (a,c)
      links = [Transmission(a,c),Transmission(b,parent)]
      push!(joint,logtarget(q,EpidemicState(h;transmissions=links)))
      conditional = source_probabilities(p.model,h)
      push!(marginal,logtarget(p,EpidemicState(h)) + log(conditional[b][parent]))
    end
    for problem in (p,q)
      fit = MCMC(problem)
      start!(rng,fit;history=h)
      iterate!(rng,fit,32)
      draws = only(fit.markov_chains).draws
      @test any(d -> first(d.history).individual == j,draws)
      @test all(d -> [e.time for e in d.history] == [1.,2.],draws)
      @test all(d -> logtarget(problem,d) ≈ sum(d.components),draws)
    end
  end
  for scores in (joint,marginal)
    mass = exp.(scores .- maximum(scores))
    @test mass ./ sum(mass) ≈ [0.495,0.005,0.495,0.005]
  end
  proposals = [Pathogen._case_proposal(rng,p) for _ in 1:24]
  @test all(a -> a.logdensity ≈ -log(2),proposals)
  @test Set(first(a.history).individual for a in proposals) == Set([1,2])
  fit = MCMC(q)
  start!(rng,fit,2)
  @test all(c -> isfinite(logtarget(q,c.current)),fit.markov_chains)
end

@testset "A roster gives the events, while the reports can put both on one day" begin
  people = Population(DataFrame(id=1:2))
  disease = SI(SourceRates(1.,[0. 2.; 0. 0.]))
  model = ILM(people,disease; initial=[:S,:S],window=(0.,3.),conditioning=:first_event)
  # The dates in the roster are placeholders. The two exact reports
  # put person 1 first in roster order, so they can infect person 2.
  roster = History(model,[Event(2,:S=>:I,1.),Event(1,:S=>:I,2.)])
  problem = InferenceProblem(model;event_roster=roster,
    constraints=[EventWindow(i,:S=>:I,1.) for i in 1:2])
  rng = MersenneTwister(853)
  proposal = Pathogen._fixed_membership_dates(rng,problem,roster)
  @test proposal !== nothing
  if proposal !== nothing
    @test proposal.logdensity == 0.
    h = proposal.history
    @test [(e.individual,e.time) for e in h] == [(1,1.),(2,1.)]
    @test isempty(Pathogen._date_groups(problem,h))
    @test source_probabilities(model,h)[EpisodeID(2,1)][EpisodeID(1,2)] ≈ 2/3
    @test logtarget(problem,EpidemicState(h)) ≈ log(3/2)
    @test length(start!(rng,MCMC(problem),EpidemicState(h)).markov_chains) == 1
    # The same times are a poor starting guess when neither date is fixed.
    free = InferenceProblem(model; event_roster=roster)
    @test_throws ArgumentError start!(rng,MCMC(free); history=h)
    @test_throws ArgumentError start!(rng,MCMC(free),EpidemicState(h))
    fit = start!(rng,MCMC(problem);attempts=1)
    @test only(fit.markov_chains).current.history.events == h.events
  end
end

@testset "Zero hazards can separate orders under pair exchanges" begin
  pop = Population(DataFrame(id=1:3))
  # Only 123 and 312 are possible. Neither can reach the other in one swap.
  rates = (infection=(p,pop,i,states,period) -> i == (2,3,1)[period] ? 0.0 : 1.0,)
  model = EpidemicModel(ILM,DiseaseGraph(SI),pop,fill(:S,3),(0.,4.),rates;
                        changes=[1.5,2.5])
  problem = InferenceProblem(model;constraints=UnorderedCaseDates(1:3,1:3))
  history = History(model,[Event(i,:infection,i) for i in 1:3])
  for (i,j) in ((1,2),(1,3),(2,3))
    @test logtarget(problem,EpidemicState(Pathogen._exchange(history,i,j))) == -Inf
  end
  rng = MersenneTwister(502)
  fit = start!(rng,MCMC(problem);history)
  iterate!(rng,fit,128)
  draws = only(fit.markov_chains).draws
  @test Set(Tuple(e.individual for e in d.history) for d in draws) ==
        Set([(1,2,3),(3,1,2)])
  @test all(d -> logtarget(problem,d) ≈ sum(d.components),draws)
end

@testset "Signed zeros represent the same event date" begin
  @test EventWindow(1,:infection,-0.0).lower === 0.0
  roster = Population(DataFrame(id=1:3))
  m = TNILM(roster,SIR(SourceRates(.1,ones(3,3)),.2);
            initial=fill(:S,3),window=(-1.,8.),conditioning=:first_event)
  reports = CaseReports([-0.,0.,2.];removals=[4.,5.,6.],removal_delay=(0.,1.))
  p = InferenceProblem(m;constraints=reports)
  @test !model_capabilities(p).case_sweep
  @test !model_capabilities(p).exact_sir_dates
end
