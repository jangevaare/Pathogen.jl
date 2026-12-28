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
  @test isfinite(logtarget(problem, EpidemicState(History(model, events))))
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
