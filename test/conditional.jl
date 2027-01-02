@testset "Conditional paths use each person's scheduled observations" begin
  model = ILM(Population(DataFrame(id=1:3)), SI(0.2); initial=fill(:S,3), window=(0,1))
  # Repeated tests coincide, with a missed visit in the middle of the roster.
  fixed = VisitSchedule([(2,0.9),(1,0.5),(2,0.3),(1,0.5)];
    sensitivity=0.8, specificity=0.9, missed=[false,false,true,false])
  tests = Union{Missing,Bool}[false,true,missing,false]
  varying = VisitSchedule([(1,0.5),(2,0.1)]; sensitivity=(i,t,p) -> p.accuracy, specificity=0.7)
  parameters = (accuracy=0.6,)
  reports = DelayedReports([Symbol("S→I")], Dict(1 => [(0.,1.)]); delay=Exponential())
  joint = CallbackObservation((rng,h,p) -> true, (h,d,p) -> 0.)
  for (extra,record) in ((reports,Report[]), (joint,true))
    channels = IndependentObservations(fixed, extra, varying)
    problem = InferenceProblem(model, channels, (tests,record,[true,false]); parameters)
    # A general callback needs the full record. Both paths must combine the
    # two schedules, preserving row order and the correct attendance mask.
    @test (problem.observation_index === nothing) == (extra === joint)
    visits = Pathogen._path_visits(problem, parameters, 1)
    @test only(keys(visits)) == 0.5
    @test exp.(visits[0.5]) ≈ [0.1*0.9*0.3, 0.8*0.2*0.6]
    constant = Pathogen._path_visits(problem, parameters, 1; fixed_only=true)
    @test exp.(constant[0.5]) ≈ [0.1*0.9, 0.8*0.2]
    changed = Pathogen._path_visits(problem, (accuracy=0.4,), 1)
    @test exp.(changed[0.5]) ≈ [0.1*0.9*0.3, 0.8*0.2*0.4]
    other = Pathogen._path_visits(problem, parameters, 2)
    @test sort(collect(keys(other))) == [0.1,0.3,0.9]
    @test other[0.3] == [0.,0.]
    @test exp.(other[0.9]) ≈ [0.9,0.2]
    @test isempty(Pathogen._path_visits(problem, parameters, 3))
  end
end

@testset "Conditional path uses other jumps and bystander survival" begin
  graph = DiseaseGraph(:SIS)
  population = Population(DataFrame(id=1:3))
  date = 0.7
  external(p, pop, i, states, period) = period == 1 ? 0.5 : 0.4
  rates = (acquire=SourceRates(external, [0.0 1.0 2.0; 0.0 0.0 0.0; 0.0 0.0 0.0]),
           recover=0.5)
  model = EpidemicModel(ILM, graph, population, fill(:S, 3), (0.0, 1.5), rates;
                       changes=[date])
  history = History(graph, model.initial, model.window, [Event(19, 2, :acquire, date)])
  law = VisitSchedule([(1, date)]; sensitivity=0.8, specificity=0.9)
  fit = MCMC(model, law, [false]; fixed_paths=Dict(2=>history.events,3=>Event[]))
  p = fit.problem.parameters
  visits = Pathogen._path_visits(fit.problem, p, 1)
  indices = Dict(s => i for (i, s) in enumerate(graph.states))
  steps = Pathogen._path_steps(StableRNG(310), LikelihoodWorkspace(model),
    model, history, p, 1, indices, Pathogen._path_requirements(fit.problem, 1), visits)
  at_jump = first(step for step in steps if step.time == date)

  # When person 1 is infectious, the two susceptible individuals have
  # extra rates 1 and 2. At person 2's jump the new period supplies the
  # external rate 0.4. A negative test multiplies by 0.9 in S and 0.2 in I.
  @test at_jump.other_exit ≈ [0.0, 3.0]
  @test exp.(at_jump.emission) ≈ [0.4 * 0.9, 1.4 * 0.2]
  @test last(steps).other_exit ≈ [0.0, 2.0]

  # A boundary with no transition marks can only be crossed by holding
  # the previous state. Backward sampling still advances one draw per step.
  @test all(isempty,at_jump.kernel.edges)
  rng, stream = StableRNG(73), StableRNG(73)
  path = Pathogen._filter_trajectory(rng,graph,steps,indices[:S],indices,())
  @test all(event -> first(event) != date,path)
  for _ in 1:length(steps)+1
    rand(stream)
  end
  @test rand(rng) == rand(stream)

  # A free starting date at a change point uses the new rate. The
  # observation sees the post-jump state, even when the old rate is zero.
  focal = History(graph, model.initial, model.window, [Event(20, 1, :acquire, date)])
  switch(p, pop, i, states, period) = period == 1 ? 0.0 : 0.4
  changed = EpidemicModel(ILM, graph, population, model.initial, model.window,
                          (acquire=switch, recover=0.5); changes=[date])
  steps = Pathogen._path_steps(StableRNG(311), LikelihoodWorkspace(changed),
    changed, focal, p, 1, indices, Pathogen._path_requirements(fit.problem, 1), visits)
  boundary = first(step for step in steps if step.time == date)
  @test first.(boundary.kernel.edges[indices[:S]]) == [graph.index[:acquire]]
  @test exp(boundary.emission[indices[:I]]) ≈ 0.2
end

@testset "Conditional paths retain parallel marks and respect event windows" begin
  rng = StableRNG(612)
  population = Population(DataFrame(id=[1]))
  graph = DiseaseGraph([:S, :I], [
    Transition(:household, :S, :I; acquisition=true),
    Transition(:community, :S, :I; acquisition=true)
  ]; infectious=[:I])
  model = EpidemicModel(ILM, graph, population, [:S], (0.0, 2.0),
                        (household=0.5, community=1.5))
  # The input uses equivalent graph declarations in a different order.
  input_graph = DiseaseGraph(reverse(graph.states), reverse(graph.transitions); infectious=[:I])
  initial = History(input_graph, [:S], model.window, [Event(3, 1, :household, 1.0)])
  fit = MCMC(model, VisitSchedule([(1, 2.0)]), [true])
  start!(rng, fit; history=initial)
  iterate!(rng, fit, 24; moves=(ConditionalPath(1),))
  draws = first(fit.markov_chains).draws
  @test all(d -> length(d.history) == 1 && state_at(d.history, 1, 2.0) === :I, draws)
  @test Set(first(d.history).transition for d in draws) == Set([:household, :community])
  @test length(Set(first(d.history).time for d in draws)) > 1
  @test all(d -> sum(replay(fit, d)) ≈ sum(d.score), draws)

  # The first acquisition coincides with a new rate period and an
  # immediately positive visit. The second has a finite occurrence window.
  graph = DiseaseGraph(:SIS)
  acquire(p, pop, i, states, period) = period == 1 ? 0.0 : 1.0
  model = EpidemicModel(ILM, graph, population, [:S], (0.0, 3.0),
                        (acquire=acquire, recover=2.0); changes=[0.3])
  pin = Event(31, 1, :acquire, 0.3)
  history = History(graph, [:S], model.window,
                    [pin, Event(32, 1, :recover, 0.6), Event(33, 1, :acquire, 1.3)])
  constraints = [EventWindow(1, :acquire, 0.3),
                 EventWindow(1, :acquire, 1.1, 1.6; occurrence=2)]
  fit = MCMC(model, VisitSchedule([(1, 0.3)]), [true]; constraints=constraints, nmax=4)
  start!(rng, fit; history=history)
  iterate!(rng, fit, 24; moves=(ConditionalPath(),))
  draws = first(fit.markov_chains).draws
  second_times = Float64[]
  for d in draws
    events = collect(acquisitions(d.history, 1))
    @test first(events) == pin
    @test length(d.history) <= 4
    @test state_at(d.history, 1, pin.time; side=:left) === :S
    @test state_at(d.history, 1, pin.time) === :I
    @test 1.1 <= events[2].time <= 1.6
    @test sum(replay(fit, d)) ≈ sum(d.score)
    push!(second_times, events[2].time)
  end
  @test length(unique(second_times)) > 1
end

@testset "Phylodynamic conditional paths insert and remove an unsampled intermediary" begin
  rng = StableRNG(6104)
  graph = DiseaseGraph(:SIS)
  population = Population(DataFrame(id=1:3))
  initial, window = [:I, :S, :S], (0.0, 1.25)
  rates = (acquire=SourceRates(0.0, [0.0 1.0 0.5; 0.0 0.0 1.0; 0.0 0.0 0.0]),
           recover=0.5)
  genetics = GeneticData(JC69(0.3), [SequenceSample(70, 1, 0.75, RNASeq("A")),
                                    SequenceSample(80, 3, 1.10, RNASeq("A"))])
  model = EpidemicModel(PhyloILM, graph, population, initial, window, rates; genetics=genetics)
  downstream = Event(91, 3, :acquire, 1.0)
  child = EpisodeID(3, downstream.id)
  known = History(graph, initial, window, [downstream])
  fit = MCMC(model; fixed_paths=Dict(1=>Event[],3=>[downstream]))
  start!(rng, fit; history=known, sources=[Transmission(child, EpisodeID(1, 0))])
  iterate!(rng, fit, 64; moves=(ConditionalPath(),))
  draws = first(fit.markov_chains).draws
  present = [!isempty(acquisitions(d.history, 2)) for d in draws]
  @test any(present[j] && !present[j-1] for j in 2:length(present))
  @test any(!present[j] && present[j-1] for j in 2:length(present))
  @test any(any(l.child == child && l.source !== nothing && l.source.individual == 2
                for l in d.sources) for d in draws)
  @test length(Set(d.score.genetic for d in draws)) > 1
  @test all(d -> collect(events_for(d.history, 3)) == [downstream], draws)
  @test all(d -> isfinite(d.score.genetic) && sum(d.score) ≈ sum(replay(fit, d)), draws)
end

@testset "Dated samples constrain a hidden host on both sides of recovery" begin
  rng = StableRNG(245)
  samples = [SequenceSample(70, 1, 0.0, RNASeq("A")), SequenceSample(85, 1, 3.0, RNASeq("C"))]
  model = EpidemicModel(PhyloILM, DiseaseGraph(:SIS), Population(DataFrame(id=[1])), [:I],
                        (0, 4), (acquire=SourceRates(0.8, zeros(1, 1)), recover=0.9);
                        genetics=GeneticData(JC69(0.25), samples))
  fit = MCMC(model, VisitSchedule([(1, 1.5)]), [false])
  start!(rng, fit; initializer=GuidedStart(), attempts=1)
  iterate!(rng, fit, 8; moves=(ConditionalPath(),))
  for d in first(fit.markov_chains).draws
    @test state_at(d.history, 1, 1.5) === :S
    @test state_at(d.history, 1, 3.0) === :I
    # With no other hosts the two sequences have independent ancestors.
    @test length(genealogy(model, d.history, d.sources)) == 2
    @test d.score.genetic ≈ 2 * log(0.25)
    @test d.score ≈ replay(fit, d)
  end
end

@testset "Pinned acquisitions leave subsequent recovery uncertain" begin
  rng = StableRNG(8163)
  m = EpidemicModel(ILM, DiseaseGraph(:SIS), Population(DataFrame(id=[1])), [:S],
                    (0, 1), (acquire=1.0, recover=1.0))
  fit = MCMC(m; constraints=[EventWindow(1, :acquire, 0.5)])
  start!(rng, fit; attempts=1)
  @test first(Pathogen._default_moves(fit.problem, nothing, false)) isa ConditionalPath
  iterate!(rng, fit, 48)
  draws = first(fit.markov_chains).draws
  @test all(d -> first(d.history).time == 0.5, draws)
  @test any(d -> length(d.history) > 1, draws)
  @test any(d -> length(d.history) == 1, draws)
  @test all(d -> d.score ≈ replay(fit, d), draws)
  # Unit rates make the number of jumps after the pin Poisson(1/2).
  # A hard pin contributes the density of its marked jump.
  for n in 0:2
    d = History(m.graph, m.initial, m.window,
       [Event(j, 1, isodd(j) ? :acquire : :recover, 0.5 + 0.1*(j-1)) for j in 1:n+1])
    @test replay(m,d).epidemic == -1
  end
  before = first(fit.markov_chains).current
  @test_throws ArgumentError iterate!(rng, fit, 1; moves=(ConditionalPath(; max_grid=1),))
  @test first(fit.markov_chains).current === before
  @test_throws ArgumentError start!(rng, MCMC(m); initializer=GuidedStart(max_grid=0))
  @test_throws ArgumentError ConditionalPath(1; max_grid=-1)
end

using SparseArrays

@testset "An unchanged conditional trajectory can reuse the history" begin
  g = DiseaseGraph(:SIS)
  h = History(g, [:S,:S], (-1.,2.), [Event(4,1,:acquire,0.), Event(9,1,:recover,1.)])
  acquire, recover = g.index[:acquire], g.index[:recover]
  try_path(i, path) = Pathogen._path_history(h, g, i, path)
  @test try_path(2, Tuple{Float64,Int}[]) === h
  @test try_path(1, [(0.,acquire),(1.,recover)]) === h
  @test isempty(try_path(1, Tuple{Float64,Int}[]).events)
  @test try_path(2, [(0.5,acquire)]).events[2].individual == 2
  shifted = try_path(1, [(0.,acquire),(1.2,recover)])
  @test shifted.events[1] == h.events[1]
  @test shifted.events[2].time == 1.2
  @test shifted.events[2].id != 9
  @test h.events[2].time == 1.
  # The event constructor canonicalizes signed zero.
  @test try_path(1, [(-0.,acquire),(1.,recover)]) === h
end

@testset "Sparse trajectory boundaries preserve competing sources" begin
  # Person 3 never interacts with the focal person 1, but competes
  # with 1 to infect 2. Person 5 remains susceptible throughout.
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:5))
  graph_rates = sparse([1,3,4,1], [2,2,1,5], [2.0,4.0,1.0,3.0], 5,5)
  candidates = [[4], [1,3], Int[], Int[], [1]]
  lazy = LocalRate((p,pop,i,j,states,period) -> graph_rates[j,i])
  h = History(g, fill(:S,5), (0,3), [Event(1,3,:acquire,0.4), Event(2,4,:acquire,0.8),
      Event(7,1,:acquire,0.9), Event(3,2,:acquire,1.2), Event(4,3,:recover,1.8), Event(5,2,:recover,2.1),
      Event(6,2,:acquire,2.5)])
  indices = Dict(:S => 1, :I => 2)
  for rate in (SourceRates(0.5,graph_rates), SourceRates(0.5,lazy; candidates=candidates),
               SourceRates(0.5,Matrix(graph_rates)))
    m = EpidemicModel(ILM, g, pop, h.initial, h.window, (acquire=rate,recover=0.5))
    steps = Pathogen._path_steps(StableRNG(50), LikelihoodWorkspace(m), m, h, NamedTuple(),
                                 1, indices, (), Dict{Float64,Vector{Float64}}())
    sparse_support = rate.pair === graph_rates || rate.pair === lazy
    @test all(t -> any(x -> x.time == t, steps) == !sparse_support, (0.4, 1.8))
    @test any(x -> x.time == 0.8, steps)
    # Guidance uses the same structural support. A repair keeps all
    # jumps, even when some of them are outside the focal neighborhood.
    guide(affected) = Pathogen._path_steps(StableRNG(51), LikelihoodWorkspace(m), m, h,
      NamedTuple(), 1, indices, (), Dict{Float64,Vector{Float64}}(); guided=2, affected)
    start = guide(nothing)
    @test all(t -> any(x -> x.time == t, start) == !sparse_support, (0.4, 1.8))
    @test any(x -> x.time == 0.8, start)
    repair = guide(Set([3]))
    @test all(t -> any(x -> x.time == t, repair), (0.4, 0.8, 1.2, 1.8))
    @test exp.(first(x.emission for x in repair if x.time == 1.2)) ≈ [4.5,6.5]
    # The incoming pressure after person 4 acquires is 1.5. The
    # opportunity at 0.9 uses Ω = 1.5 × 1.5 for both possible states.
    kernel = first(x.kernel for x in steps if x.time == 0.9)
    @test exp(last(first(kernel.edges[2]))) ≈ 0.5 / 2.25
    @test exp.(first(x.emission for x in steps if x.time == 1.2)) ≈ [4.5,6.5]
    @test exp.(first(x.emission for x in steps if x.time == 2.5)) ≈ [0.5,2.5]
    @test sum(x.gap * x.other_exit[2] for x in steps) ≈ 3 * 3.0 + 2 * (1.2 + 0.4)
  end
end

@testset "Infectious stages with shared exposure" begin
  # A carrier can acquire another strain. Both stages expose person
  # 2 equally, but only the second exposes person 3.
  pop = Population(DataFrame(id=1:3))
  g = DiseaseGraph([:carrier, :active], [Transition(:acquire, :carrier, :active; acquisition=true)];
                   infectious=[:carrier, :active])
  pair(p,pop,i,j,states,period) = i == 2 ? 1e20 : states[j] == :active ? 2.0 : 0.0
  for risk in (pair, LocalRate(pair))
    rate = SourceRates(0.5, risk; candidates=[Int[], [1], [1]])
    m = EpidemicModel(ILM, g, pop, fill(:carrier, 3), (0,1), (acquire=rate,))
    work = LikelihoodWorkspace(m)
    Pathogen._reset!(work,m)
    @test last(Pathogen._trajectory_rates!(work, m, NamedTuple(), 1, 1, true)) == [0,2]
  end
end

@testset "Conditional survival retains a third scale of transmission pressure" begin
  pop = Population(DataFrame(id=1:4))
  g = DiseaseGraph([:carrier, :active], [Transition(:acquire, :carrier, :active; acquisition=true)];
                   infectious=[:carrier, :active])
  function across_recipients(p, pop, i, j, states, period)
    i == 2 && return 2.0^120
    i == 3 && return 2.0^60
    return states[j] === :active ? 1.0 : 0.0
  end
  function within_recipient(p, pop, i, j, states, period)
    j == 3 && return 2.0^120
    j == 4 && return 2.0^60
    return states[j] === :active ? 1.0 : 0.0
  end
  for (pair, candidates) in ((across_recipients, [Int[], [1], [1], [1]]),
                             (within_recipient, [Int[], [1, 3, 4], Int[], Int[]]))
    for risk in (pair, LocalRate(pair))
      rate = SourceRates([1.0, 0.0, 0.0, 0.0], risk; candidates=candidates)
      m = EpidemicModel(ILM, g, pop, fill(:carrier, 4), (0, 1), (acquire=rate,))
      h = History(g, m.initial, m.window)
      work = LikelihoodWorkspace(m)
      rates, exits, other = Pathogen._trajectory_rates!(work, m, NamedTuple(), 1, 1, true)
      @test rates == [1.0]
      @test exits == [1.0, 0.0]
      @test other == [0.0, 1.0]
      visits = Dict{Float64,Vector{Float64}}()
      steps = Pathogen._path_steps(StableRNG(31), work, m, h, NamedTuple(), 1,
                                   Dict(:carrier => 1, :active => 2), (), visits)
      @test sum(step.gap * step.other_exit[2] for step in steps) ≈ 1.0

      fit = MCMC(m; fixed_paths=Dict(i=>Event[] for i in 2:4))
      start!(StableRNG(32), fit; history=h)
      draw = first(fit.markov_chains).current
      # The no-jump mass and the acquisition density at any t are both
      # exp(-1) after removing the two common bystander costs.
      @test conditional_status(fit, draw, 1, 0.5).ever ≈ 0.25
      @test conditional_status(fit, draw, 1).ever ≈ 0.5
    end
  end
end

@testset "The focal survival term survives cancellation" begin
  # A third person has a very large, constant hazard. It has no bearing
  # on the first person's path. Only a rate of 2 to person 2 varies.
  pop = Population(DataFrame(id=1:3))
  m = EpidemicModel(ILM, DiseaseGraph(:SIS), pop, fill(:S,3), (0,1),
    (acquire=SourceRates([0.5,0.1,1e20], sparse([1],[2],[2.0],3,3)),recover=0.5))
  work = LikelihoodWorkspace(m)
  rates, exits, other = Pathogen._trajectory_rates!(work, m, NamedTuple(), 1, 1, true)
  @test rates == exits == [0.5,0.5]
  @test other == [0.0,2.0]
  @test work.updates.reverse[1][1] == [2]
end

@testset "Conditional paths ignore unrelated large rates and evidence" begin
  pop = Population(DataFrame(id=1:3))
  function total(p, pop, j, states, period)
    j == 1 && return 1.0
    j == 2 && return states[1] === :I ? 2.0 : 0.0
    return 1e20
  end
  m = EpidemicModel(ILM, DiseaseGraph(:SIS), pop, fill(:S, 3), (0,1),
                    (acquire=total, recover=0.0))
  _, exits, other = Pathogen._trajectory_rates!(LikelihoodWorkspace(m), m, NamedTuple(), 1, 1, true)
  @test exits == [1.0, 0.0]
  @test other == [0.0, 2.0]
  # No recovery. After the acquisition, the susceptible bystander
  # contributes survival exp(-2(1-t)). The third person's rate cancels.
  mass = exp([-1.0 1.0; 0.0 -other[2]])[1,:]
  @test mass[2] / sum(mass) ≈ (1-exp(-1)) / (2-exp(-1))

  lone = EpidemicModel(ILM, SI, Population(DataFrame(id=[1])), [:S], (0, 1), (infection=1.0,))
  test = VisitSchedule([(1,1.0)]; sensitivity=0.8, specificity=0.9)
  constant = CallbackObservation((rng,h,p) -> true, (h,d,p) -> -1e20)
  base = MCMC(lone, test, [true])
  both = MCMC(lone, IndependentObservations(test, constant), ([true], true))
  h = History(lone.graph, lone.initial, lone.window)
  acquired = History(lone.graph, lone.initial, lone.window, [Event(1,1,:infection,0.5)])
  p = NamedTuple()
  @test Pathogen._observation_difference(both.problem, h, p, acquired, p) ≈ log(8.0)
  @test Pathogen._observation_difference(both.problem, h, p, acquired, p; skip_visits=true) == 0
  for fit in (base, both)
    start!(StableRNG(12), fit; history=h)
    iterate!(StableRNG(500), fit, 16; moves=(ConditionalPath(),))
  end
  paths(fit) = [d.history.events for d in first(fit.markov_chains).draws]
  @test any(x -> !isempty(x), paths(base))
  @test paths(base) == paths(both)
end

@testset "A conditional edit scores a delayed report only once" begin
  calls = Ref(0)
  detection(h, onset, p) = (calls[] += 1; 0.7)
  model = EpidemicModel(ILM, SI, Population(DataFrame(id=[1])), [:S], (0.,3.), (infection=1.,))
  law = DelayedReports([:infection],Dict(1=>[(0.,3.)]);delay=Exponential(),detection)
  fit = MCMC(model,law,[Report(1,2.)])
  h = History(model,[Event(1,:infection,0.5)])
  start!(StableRNG(216),fit;history=h)
  initial = only(fit.markov_chains).current
  proposal = retime(h,first(h).id,1.)
  calls[] = 0
  updated = Pathogen._path_accept(StableRNG(217),LikelihoodWorkspace(model),fit.problem,
                                  initial,proposal,0.;conditional=true)
  @test calls[] == 1
  # The observation ratio is exp(0.5) so this move is always accepted.
  @test updated.history.events == proposal.events
  @test updated.score.observation ≈ initial.score.observation + 0.5
  @test replay(fit,updated) ≈ updated.score
end

@testset "Small contributions survive inside a single rate or reporting law" begin
  # The external risk and the focal contribution are for the same
  # bystander. A general callback must agree with an equivalent matrix.
  pop = Population(DataFrame(i=1:2))
  for pair in ([0.0 2.0; 0.0 0.0], (p, pop, i, j, states, period) -> 2.0)
    m = EpidemicModel(ILM, SI, pop, [:S,:S], (0,1),
      (infection=SourceRates([1.0,1e20], pair),))
    _, _, other = Pathogen._trajectory_rates!(LikelihoodWorkspace(m), m, NamedTuple(), 1, 1, true)
    @test other == [0.0, 2.0]
  end

  # The unit delay density exp(t - 1) cancels the epidemic density
  # exp(-t) for person 1. Person 2 contributes a large common log term.
  limit = 1e20
  model = EpidemicModel(ILM, SI, pop, [:S,:S], (0,limit),
    (infection=LocalRate((p, pop, i, states, period) -> period == 1 ? 1.0 : 0.0),);
    changes=[1.0])
  h = History(model.graph, model.initial, model.window,
              [Event(1,1,:infection,0.25), Event(2,2,:infection,0.5)])
  proposed = retime(h, 1, 0.75)
  law = DelayedReports([:infection], Dict(i=>[(0.0,limit)] for i=1:2);
                       delay=Exponential(), detection=1.0)
  data = [Report(1,1.0), Report(2,limit)]
  fit = MCMC(model, law, data; fixed_paths=Dict(2=>events_for(h,2)))
  p = NamedTuple()
  @test observation_loglikelihood(h,law,data) == observation_loglikelihood(proposed,law,data)
  change = Pathogen._observation_difference(fit.problem, h, p, proposed, p; skip_visits=true)
  @test change ≈ 0.5
  @test change + replay(model,proposed).epidemic ≈ replay(model,h).epidemic
  start!(StableRNG(66), fit; history=h)
  draw = first(fit.markov_chains).current
  edit = Pathogen._edit_score!(LikelihoodWorkspace(model), fit.problem, draw, proposed)
  @test edit.observation ≈ 0.5
end

@testset "Ordered lookups retain nonfocal jumps and exact boundaries" begin
  g = DiseaseGraph(:SIS)
  jumps = [Event(1,:acquire,-0.5), Event(2,:acquire,0.),
           Event(1,:recover,0.), Event(3,:acquire,0.), Event(2,:recover,1.)]
  h = History(g, fill(:S,3), (-1.,2.), jumps;ties=:course)
  for i in 1:3
    row = 1
    for t in (-1.,-0.5,prevfloat(0.),-0.,0.,nextfloat(0.),1.,2.)
      expected = findlast(e -> e.individual != i && e.time == t, h.events)
      row, other = Pathogen._other_event_index(h,i,row,t)
      @test other == something(expected,0)
    end
  end
end

# Put exactly one proposed jump at the midpoint of the interval.
struct MidpointGridRNG <: AbstractRNG end
Random.rand(::MidpointGridRNG, ::Poisson) = 1
Random.rand(::MidpointGridRNG) = 0.5

@testset "A virtual jump cannot coincide with an event outside the neighborhood" begin
  pop = Population(DataFrame(id=1:2))
  m = ILM(pop, SI(SourceRates(1., spzeros(2,2))); initial=[:S,:S], window=(0.,1.))
  # The two people have no edge, so the second person's event does
  # not split the grid. It must still rule out a jump at its exact time.
  for t in (prevfloat(0.5), 0.5, nextfloat(0.5))
    h = History(m, [Event(2,:S=>:I,t)])
    steps = Pathogen._path_steps(MidpointGridRNG(), LikelihoodWorkspace(m),
      m, h, NamedTuple(), 1, m.graph.state_index, (), Dict{Float64,Vector{Float64}}())
    @test [s.time for s in steps] == (t == 0.5 ? [1.] : [0.5,1.])
  end

  pin = EventWindow(1,only(m.graph.transitions).name,0.5)
  fit = MCMC(m; constraints=[pin])
  required = Pathogen._path_requirements(fit.problem,1)
  for t in (prevfloat(0.5), 0.5, nextfloat(0.5))
    h = History(m, [Event(2,:S=>:I,t)])
    steps = Pathogen._path_steps(MidpointGridRNG(), LikelihoodWorkspace(m),
      m, h, NamedTuple(), 1, m.graph.state_index, required, Dict{Float64,Vector{Float64}}())
    if t == 0.5
      @test steps === nothing
    else
      @test only(s.time for s in steps if s.pinned) == 0.5
    end
  end
end
