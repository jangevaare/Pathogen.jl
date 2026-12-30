@testset "Individual-level model families" begin
  @test ILM <: AbstractILM
  @test TNILM <: AbstractILM && !(TNILM <: ILM)
  @test PhyloILM <: AbstractILM && !(PhyloILM <: ILM)
end

@testset "Transition identities and finite histories" begin
  states = [:at_risk, :infected, :mild, :severe, :recovered, :protected,
            :ward, :isolating, :released]
  edges = [Transition(:local, :at_risk, :infected; acquisition=true),
           Transition(:imported, :at_risk, :infected; acquisition=true),
           Transition(:improve, :infected, :mild), Transition(:worsen, :infected, :severe),
           Transition(:clear, :mild, :at_risk), Transition(:admit, :severe, :ward)]
  graph = DiseaseGraph(states, edges; infectious=[:mild, :severe],
                       labels=Dict(:at_risk => "At risk"), colors=Dict(:at_risk => :gray))
  events = [Event(12, 1, :local, 0.2), Event(5, 2, :imported, 0.4),
            Event(2, 1, :improve, 0.5), Event(1, 1, :clear, 1.0),
            Event(3, 1, :imported, 1.5)]
  h = History(graph, fill(:at_risk, 2), (0, 2), reverse(events))
  @test collect(h) == events
  @test [e.id for e in events_for(h, 1)] == [12, 2, 1, 3]
  @test [e.id for e in acquisitions(h, 1)] == [12, 3]
  @test state_at(h, 1, 0.2; side=:left) == :at_risk
  @test state_at(h, 1, 0.2) == :infected
  @test state_at(h, 1, 1) == :at_risk
  @test sum(summary(h).count) == 2
  @test sum(state_counts(h, 0.2)[s] for s in states) == 2
  @test state_counts(h, 0.5)[:mild] == 1
  @test state_counts(h, 0.5; side=:left)[:mild] == 0
  @test state_counts(h, 0.5; side=:left)[:infected] == 2
  @test_throws ArgumentError state_counts(h, -1)
  @test_throws ArgumentError state_at(h, 1, 2.1)
  @test_throws ArgumentError state_at(h, 1, 0; side=:neither)
  other = DiseaseGraph([:at_risk, :severe], [Transition(:local, :at_risk, :severe)])
  @test transition(other, :local).to == :severe
  @test transition(graph, :local).to == :infected
  @test !transition(other, :local).acquisition
  for g in (other,DiseaseGraph(:SIS),DiseaseGraph(:SIRS),DiseaseGraph(:SEIRS),graph)
    @test all(transition(g,t.name) === t for t in g.transitions)
    @test_throws KeyError transition(g,:absent)
    @test_throws ArgumentError History(g,[first(g.states)],(0,1),[Event(1,:absent,0.5)])
  end
  @test [e.id for e in retime(h, 5, 0.1)] == [5, 12, 2, 1, 3]
  @test first(h).id == 12
  @test_throws ArgumentError retime(h, 5, 0.2)
  @test_throws ArgumentError retime(h, 2, 0.1)
  @test_throws ArgumentError retime(h, 1, 0.0)
  @test_throws ArgumentError retime(h, 3, 2.1)
  @test_throws ArgumentError retime(h, 4, 1.2)
  @test_throws ArgumentError History(graph, [:at_risk], (0, 2), events)
  @test_throws ArgumentError History(graph, [:absent], (0, 2))
  @test_throws ArgumentError History(graph, [:mild], (0, Inf))
  @test_throws ArgumentError History(graph, [:mild], (-floatmax(Float64), floatmax(Float64)))
  @test_throws ArgumentError History(graph, [:mild], (0, 2), [Event(1, 1, :onset, 1)])
  @test_throws ArgumentError History(graph, [:mild], (0, 2), [
    Event(1, 1, :clear, 1), Event(1, 1, :local, 2)])
  @test_throws ArgumentError Event(1, 1, :mild, NaN)
  @test_throws ArgumentError DiseaseGraph([:a, :a], Transition[])
  @test_throws ArgumentError DiseaseGraph([:a, :b], edges)
  @test_throws ArgumentError DiseaseGraph(states, [edges; edges])
  @test_throws ArgumentError DiseaseGraph(states, edges; infectious=[:absent])
  recipe = Pathogen.RecipesBase.apply_recipe
  @test length(recipe(Dict{Symbol,Any}(), h)) == 9
  s = first(recipe(Dict{Symbol,Any}(), h, :at_risk))
  @test s.args == ([0, 0.2, 0.4, 1.0, 1.5, 2.0], [2, 1, 0, 1, 0, 0])
  @test s.plotattributes[:linecolor] == :gray
  @test s.plotattributes[:label] == "At risk"
  @test s.plotattributes[:seriestype] == :steppost
  @test Pathogen._count_by_state(h, :mild, 0.5) == 1
  @test_throws ArgumentError Pathogen._count_by_state(h, :other, 0.5)
end

@testset "Chronological event slices include empty and repeated paths" begin
  g = DiseaseGraph(:SIS)
  initial = fill(:S,5)
  events = [Event(3,5,:acquire,1.), Event(4,2,:acquire,1.), Event(1,2,:recover,3.),
            Event(5,5,:recover,4.), Event(2,2,:acquire,5.)]
  h = History(g, initial, (0,6), reverse(events); ties=:course)
  initial[2] = :I
  @test h.initial[2] == :S
  for i in 1:5
    @test collect(events_for(h,i)) == filter(e -> e.individual == i, events)
  end
  empty_history = History(g,initial,(0,1))
  @test all(i -> isempty(events_for(empty_history,i)), 1:5)
  @test_throws ArgumentError History(g,fill(:unknown,5),(0,1))
  @test_throws ArgumentError History(g,[:S,:I,:unknown],(0,1))
end

@testset "Separation of entry episodes, infectiousness and conditioning" begin
  g = DiseaseGraph(:SEIRS)
  @test g.episode_states == Set([:E, :I])
  @test g.infectious == Set([:I])
  @test transition(g, :acquire).to == :E
  @test transition(g, :wane).to == :S
  @test_throws ArgumentError DiseaseGraph(g.states, g.transitions; infectious=[:I], episode_states=[:I])
  pop = Population(DataFrame(id=1:3))
  h = History(g, [:E, :S, :R], (0, 4),
    [Event(1, 1, :progress, 1), Event(2, 2, :acquire, 2), Event(3, 3, :wane, 3)])
  rates = (acquire=SourceRates(0.5, ones(3, 3)), progress=0.5, recover=1.0, wane=0.1)
  model = EpidemicModel(TNILM, g, pop, h.initial, h.window, rates)
  child = EpisodeID(2, 2)
  @test source_probabilities(model, h)[child][EpisodeID(1, 0)] ≈ 2/3
  @test isempty(collect(acquisitions(h, 1)))
  @test sum(replay(model, retime(h, 1, 2.5);
                   sources=[Transmission(child, EpisodeID(1, 0))])) == -Inf
  @test_throws ArgumentError EpidemicModel(ILM, g, pop, h.initial, h.window, rates; conditioning=:other)
  # The roster order within a tied column determines the second jump rate.
  tied = History(DiseaseGraph(SIR), [:S, :S, :I], (0., 2.),
                 [Event(1,1,:infection,1.), Event(2,2,:infection,1.),
                  Event(3,3,:removal,1.)]; ties=:course)
  @test [e.individual for e in tied] == [1, 2, 3]
  @test History(tied.graph,tied.initial,tied.window,reverse(tied.events);
                ties=:course).events == tied.events
  @test_throws ArgumentError History(tied.graph,tied.initial,tied.window,
    [Event(typemax(Int),1,:infection,0.5), Event(typemax(Int),2,:infection,1.)])
  @test state_at(tied, 1, 1; side=:left) === :S
  @test state_at(tied, 1, 1) === :I
  pressure = SourceRates(0.0, [0.0 2 0; 7 0 0; 1 1 0])
  x = (infection=pressure, removal=0.5)
  legacy = EpidemicModel(ILM, tied.graph, pop, tied.initial, tied.window, x; conditioning=:first_event)
  @test replay(legacy, tied).epidemic ≈ log(1/2.5) + log(3) + log(0.5)
  fixed = EpidemicModel(ILM, tied.graph, pop, tied.initial, tied.window, x)
  @test replay(fixed, tied).epidemic == -Inf
end

@testset "Person networks distinguish entry episodes from bystanders" begin
  h = History(DiseaseGraph(SIR), [:I, :S, :R], (0, 1))
  net = TransmissionNetwork(h, Transmission[])
  @test isempty(Pathogen._episode_links(h, net))
  for k in 1:3
    bad = deepcopy(net)
    bad.external[k] = !net.external[k]
    @test_throws ArgumentError Pathogen._episode_links(h, bad)
  end
  net.internal[1, 2] = true
  @test_throws ArgumentError Pathogen._episode_links(h, net)
end

@testset "Implicit IDs skip later explicit IDs without depending on their size" begin
  g = DiseaseGraph(:SIS)
  m = typemax(Int)
  items = [Event(1,:acquire,1.), Event(2,2,:acquire,2.), Event(1,:recover,3.),
           Event(m,3,:acquire,4.), Event(1,:acquire,5.)]
  h = History(g, fill(:S,3), (0.,6.), items)
  @test [e.id for e in h] == [1,2,3,m,4]
  @test_throws ArgumentError History(g,fill(:S,3),(0.,6.),[items; Event(m,3,:recover,5.5)])

  # Matching events keep their IDs. Even the dropped IDs stay reserved
  # during a replacement, to avoid attaching an old link to a new event.
  acquire, recover = g.index[:acquire], g.index[:recover]
  path = [(1.,acquire),(2.5,recover),(3.5,acquire),(4.5,recover)]
  next = Pathogen._path_history(h,g,1,path)
  @test [e.id for e in events_for(next,1)] == [1,5,6,7]
  @test only(events_for(next,3)).id == m
  empty = Pathogen._path_history(h,g,1,Tuple{Float64,Int}[])
  @test [e.id for e in empty] == [2,m]
end

@testset "Gaps in supplied IDs do not change duplicate checks" begin
  g = DiseaseGraph(:SIS)
  for last in (6,7,typemax(Int))
    items = [Event(1,1,:acquire,1.), Event(3,2,:acquire,2.), Event(last,3,:acquire,3.)]
    h = History(g,fill(:S,3),(0.,4.),items)
    @test h.events == items
    items[2] = Event(last,2,:acquire,2.)
    @test_throws ArgumentError History(g,fill(:S,3),(0.,4.),items)
  end
end

@testset "Replacing one path preserves event identities and history checks" begin
  g = DiseaseGraph(:SIS)
  h = History(g,fill(:S,3),(0.,5.),[
    Event(2,:acquire,0.6), Event(1,:acquire,1.), Event(1,:recover,3.),
    Event(3,:acquire,4.)
  ])
  replacement = [Event(2,1,:acquire,0.1), Event(3,1,:recover,0.4),
                 Event(5,1,:acquire,2.), Event(6,1,:recover,4.5)]
  replace_first(path) = Pathogen._replace_path(h,Pathogen.ReplacePath(1,path))
  for path in (replacement, reverse(replacement), Event[])
    updated = replace_first(path)
    reference = History(g,h.initial,h.window,[h.events[[1,4]]; path])
    @test updated.events == reference.events
    @test updated.offsets == reference.offsets && updated.order == reference.order
  end
  @test replace_first([Event(5,1,:acquire,0.6)]) === nothing
  @test replace_first([Event(1,1,:acquire,2.)]) === nothing
  @test replace_first([Event(5,2,:acquire,2.)]) === nothing
  @test Pathogen._replace_path(h,Pathogen.ReplacePath(4,Event[])) === nothing
  @test [e.id for e in h] == 1:4

  # Keep implicit IDs in the supplied order before binding and sorting.
  tied = History(g,h.initial,h.window,h.events;ties=:course)
  late_first = [Event(1,:recover,4.), Event(1,:acquire,0.6)]
  reference = History(g,h.initial,h.window,[h.events[[1,4]]; late_first];ties=:course)
  changed = Pathogen._edited_history(tied,Dict{Int,Float64}(),Dict(1=>late_first))
  @test changed.events == reference.events
  @test [e.id for e in events_for(changed,1)] == [3,2]
end

@testset "An edit owns its event list" begin
  g = DiseaseGraph(:SIS)
  start = [Event(2,:acquire,2.), Event(1,:acquire,1.)]
  h = History(g,[:S,:S],(0.,4.),start)
  @test first(start).time == 2.
  empty!(start)
  @test length(h) == 2

  # A date sweep can reuse its input vector for the very next sweep.
  scratch = copy(h.events)
  kept = Pathogen._with_events(h,scratch)
  empty!(scratch)
  @test kept.events == h.events

  supplied = [Event(1,:acquire,0.25)]
  changed = Pathogen._replace_path(h,Pathogen.ReplacePath(1,supplied))
  moved = retime(h,2,3.)
  empty!(supplied)
  @test first(changed).time == 0.25
  @test [e.time for e in moved] == [2.,3.]
  @test [e.time for e in h] == [1.,2.]
  @test h.events !== changed.events && h.events !== moved.events
end
