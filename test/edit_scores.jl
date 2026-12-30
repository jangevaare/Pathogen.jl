@testset "Retiming a jump includes bystander survival and the final window" begin
  # A is initially the only possible source for B. C stays susceptible.
  # Infection of B removes a rate of 0.7 but adds recovery at 0.5
  # and an extra rate of 3 for C. The total rises by 2.8.
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:3))
  pair = sparse([0.0 0.7 0.2; 0.0 0.0 3.0; 0.0 0.0 0.0])
  m = EpidemicModel(TNILM, g, pop, [:I,:S,:S], (0, 4),
                    (acquire=SourceRates(0.0, pair), recover=0.5))
  fit = MCMC(m)
  h = History(g, m.initial, m.window, [Event(1,2,:acquire,1.2)])
  start!(MersenneTwister(63), fit; history=h)
  draw = first(fit.markov_chains).current
  work = LikelihoodWorkspace(m)
  next = Pathogen._rescore(work, fit.problem, draw, retime(h, 1, 1.3))
  @test next.score.epidemic - draw.score.epidemic ≈ 2.8 * 0.1
  @test next.score ≈ replay(fit, next)
  @test work.updates.edits == 1
  # Removing the only contributor is unsupported, and leaves both the
  # current state and subsequent likelihood differences intact.
  invalid = History(g, m.initial, m.window, [h.events; Event(2,1,:recover,0.8)])
  @test Pathogen._rescore(work, fit.problem, draw, invalid) === nothing
  @test draw.history.events == h.events && draw.score == replay(fit, draw)
  again = Pathogen._rescore(work, fit.problem, next, h)
  @test again.score ≈ draw.score
  @test again.sources == draw.sources

  # A full replay every 256 sweeps limits drift from local differences.
  # A restart or a recording interval must not shift that boundary.
  schedule = (moves=(ShiftEventTime(0.1),), save_every=256)
  whole = deepcopy(fit)
  iterate!(fit, 255; schedule...)
  iterate!(fit, 3; schedule...)
  iterate!(whole, 258; schedule...)
  resumed, single = first(fit.markov_chains), first(whole.markov_chains)
  @test resumed.saved_sweeps == [0, 256]
  @test first(resumed.draws).history.events == h.events
  @test last(resumed.draws).score == replay(fit, last(resumed.draws))
  @test resumed.current.history.events == single.current.history.events
  @test resumed.current.score == single.current.score
end

@testset "Very large common exposure leaves a small but real edit" begin
  graph = DiseaseGraph([:S, :mild, :severe], [
    Transition(:acquire, :S, :mild; acquisition=true),
    Transition(:progress, :mild, :severe)
  ]; infectious=[:mild, :severe])
  # Only the fourth person's risk changes with severity. The two
  # other exposures cancel exactly, even though both are very large.
  weight(p, pop, i, j, s, k) = i == 2 ? 1e40 : i == 3 ? 1e20 : Float64(s[j] === :mild)
  rates = (acquire=SourceRates(0.0, LocalRate(weight)), progress=1.0)
  model = EpidemicModel(ILM, graph, Population(DataFrame(id=1:4)), [:mild,:S,:S,:S], (0,1), rates)
  fit = MCMC(model)
  h = History(graph, model.initial, model.window, [Event(1, 1, :progress, 0.25)])
  start!(StableRNG(58), fit; history=h)
  d = first(fit.markov_chains).current
  change = Pathogen._edit_score!(LikelihoodWorkspace(model), fit.problem, d, retime(h, 1, 0.75))
  # Each extra unit of time incurs one unit of progression hazard
  # and one of acquisition hazard for person 4.
  @test change.epidemic ≈ -1.0
end

@testset "Edits across changes, jumps, visits, suppressions and entry" begin
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:4))
  rates = SourceRates(0.1, LocalRate((p,pop,i,j,s,k) -> k*i/(j+1)))
  m = EpidemicModel(ILM, g, pop, [:S,:I,:S,:S], (0,4), (acquire=rates,recover=0.5);
                    changes=[0.5,1.8,3.1])
  h = History(g, m.initial, m.window, [Event(5,1,:acquire,0.4), Event(7,2,:recover,0.9),
              Event(2,3,:acquire,1.1), Event(9,1,:recover,2.0), Event(1,1,:acquire,3.0)])
  @test [e.id for e in events_for(h,1)] == [5,9,1]
  @test isempty(collect(events_for(h,4)))
  visits = VisitSchedule([(1,0.5),(1,2.3),(3,1.1),(4,4.0)]; sensitivity=0.8, specificity=0.9)
  reports = DelayedReports([:acquire], Dict(1=>[(0,2.1),(3,4)], 3=>[(0,4)]);
                           delay=Exponential(0.4), detection=0.75, recurrent=true,
                           suppress_on=[:recover])
  law = IndependentObservations(visits, reports)
  fit = MCMC(m, law, ([true,false,true,false], [Report(1,3.6)]))
  start!(MersenneTwister(5), fit; history=h)
  draw = first(fit.markov_chains).current
  work = LikelihoodWorkspace(m)
  edited = [retime(h, 5, 0.5), retime(h, 5, 1.3), retime(h, 7, 0.1), retime(h, 9, 2.6),
            retime(h, 1, 3.1), retime(retime(h, 5, 1.2), 1, 3.3),
            History(g, m.initial, m.window, [h.events[2:3]; Event(8,1,:acquire,2.4)]),
            History(g, m.initial, m.window, [h.events; Event(3,3,:recover,4.0)])]
  for proposal in edited
    next = Pathogen._rescore(work, fit.problem, draw, proposal)
    @test next.score ≈ replay(fit, next)
    @test Pathogen._rescore(work, fit.problem, next, h).score ≈ draw.score
  end
  @test work.updates.edits == 2 * length(edited)
  @test Pathogen._rescore(work, fit.problem, draw, retime(h, 1, 3.8)) === nothing
  @test draw.score == replay(fit, draw)
  # A missing report for another individual can depend on this person's
  # history. A general observation callback requires full rescoring.
  detection(u, onset, p) = state_at(u,1,onset.time) == :I ? 0.1 : 0.7
  law = DelayedReports([:acquire], Dict(3=>[(0,4)]); delay=Exponential(), detection=detection)
  fit = MCMC(m, law, Report[])
  start!(MersenneTwister(6), fit; history=h)
  state = first(fit.markov_chains).current
  next = Pathogen._rescore(work, fit.problem, state, retime(h,5,1.3))
  @test next.score.observation != state.score.observation
  @test next.score ≈ replay(fit, next)
end

# Make the accept/reject boundary independent of the Julia RNG version.
struct EditTestRNG <: AbstractRNG end
Random.rand(::EditTestRNG) = 0.8

@testset "Small log ratios survive a large constant hazard" begin
  m = EpidemicModel(ILM, DiseaseGraph(SI), Population(DataFrame(id=1:2)), [:S,:S],
                    (0,1), (infection=[1.0,1e20],))
  fit = MCMC(m; fixed_paths=Dict(2=>Event[]))
  h = History(m.graph, m.initial, m.window)
  proposed = History(m.graph, m.initial, m.window, [Event(1,1,:infection,0.25)])
  start!(StableRNG(18), fit; history=h)
  work = LikelihoodWorkspace(m)
  draw = first(fit.markov_chains).current
  @test replay(m, proposed).epidemic == draw.score.epidemic
  # The independence proposal matches the conditional law. The change
  # in log density (+0.75) cancels the reverse proposal term exactly.
  next = Pathogen._path_accept(EditTestRNG(), work, fit.problem, draw, proposed, -0.75)
  @test next.history.events == proposed.events
  @test work.outcome == :accepted
  later = retime(proposed, 1, 0.85)
  # Delaying the jump loses 0.6. A uniform of 0.8 must reject.
  @test Pathogen._accept_edit(EditTestRNG(), work, fit.problem, next, later, nothing, 0.0) === next
  @test work.outcome == :rejected
end

@testset "First-jump conditioning keeps the observed event set fixed" begin
  for T in (1.0,24.0)
    m = EpidemicModel(ILM, DiseaseGraph(SI), Population(DataFrame(id=[1])), [:S],
                      (0,T), (infection=1/T,); conditioning=:first_event)
    @test_throws ArgumentError MCMC(m)
    empty = History(m.graph, m.initial, m.window)
    known = History(m.graph, m.initial, m.window, [Event(1,1,:infection,T/2)])
    @test sum(replay(m, empty)) == sum(replay(m, known)) == 0.0
    fit = MCMC(m; event_roster=known)
    @test logtarget(fit.problem, EpidemicState(empty)) == -Inf
    @test isfinite(logtarget(fit.problem, EpidemicState(retime(known,1,T/3))))
    start!(StableRNG(98), fit; history=known)
    @test_throws ArgumentError start!(fit; history=empty)
    @test_throws ArgumentError iterate!(fit, 1; moves=(ConditionalPath(),))
    @test_throws ArgumentError iterate!(fit, 1; moves=(ResamplePath(),))
    iterate!(fit, 5)
    rows = first(fit.markov_chains).draws
    @test all(d -> length(d.history) == 1 && d.score == replay(fit,d), rows)
    @test any(d -> first(d.history).time != T/2, rows)
  end
end

@testset "Shared jumps update pair exposure in both directions" begin
  g = DiseaseGraph([:well,:mild,:severe], [
    Transition(:acquire,:well,:mild; acquisition=true),
    Transition(:worsen,:mild,:severe), Transition(:recover,:severe,:well)
  ]; infectious=[:mild,:severe])
  # Moving one onset changes the source's weight. Moving the recovery
  # changes both eligibility and incoming exposure from later cases.
  pop = Population(DataFrame(id=1:6))
  support = [[2,3],[1,4],[1,2],[1],[2,4],[1,2,3]]
  function varying(p, pop, i, j, states, period)
    j in support[i] || error("pair outside declared support")
    return (states[j] == :mild ? 0.2 : 0.7) * i / (j + period)
  end
  matrix = [j in support[i] ? i / (j + 1) : 0.0 for j in 1:6, i in 1:6]
  events = Event[Event(1,1,:worsen,0.2), Event(2,1,:recover,1.0)]
  for n in 1:14
    i = mod1(n, 4) + 1
    t = 0.3n
    append!(events, (Event(3n,i,:acquire,t), Event(3n+1,i,:worsen,t+0.04),
                     Event(3n+2,i,:recover,t+0.08)))
  end
  initial = [:mild; fill(:well,5)]
  h = History(g, initial, (0,5), events)
  changes = [0.3,0.7]
  for rate in (SourceRates(0.1, LocalRate(varying); candidates=support),
               SourceRates(0.1, matrix), SourceRates(0.1, sparse(matrix)),
               SourceRates(0.1, FactorizedRates(collect(1.0:6), 0.25)))
    model = EpidemicModel(ILM, g, pop, initial, h.window,
                          (acquire=rate, worsen=0.1, recover=1.5); changes=changes)
    fit = MCMC(model)
    start!(StableRNG(2), fit; history=h)
    draw = first(fit.markov_chains).current
    work = LikelihoodWorkspace(model)
    long = retime(h, 2, 4.7)
    for path in (retime(h,1,0.8), long, retime(long,1,4.6),
                 History(g, initial, h.window, [e for e in long if e.individual != 3]))
      proposal = Pathogen._rescore(work, fit.problem, draw, path)
      @test proposal.score ≈ replay(fit, proposal)
      @test Pathogen._rescore(work, fit.problem, proposal, h).score ≈ draw.score
    end
    @test work.updates.edits == 8
    @test draw.score == replay(fit, draw)
  end
end

@testset "Forward path corrections keep only the effects on others" begin
  g = DiseaseGraph([:S,:I,:D],
      [Transition(:acquire,:S,:I;acquisition=true), Transition(:exit_S,:S,:D),
       Transition(:exit_I,:I,:D)];infectious=[:I])
  for n in (1,2)
    rates = (acquire=SourceRates(1.,fill(.5,n,n)),
             exit_S=[2.0^60; zeros(n-1)],exit_I=fill(2.0^60,n))
    m = ILM(Population(DataFrame(id=1:n)),g,rates;initial=fill(:S,n),window=(0.,1.))
    old = History(g,m.initial,m.window)
    new = History(g,m.initial,m.window,[Event(1,1,:acquire,.5)])
    work = LikelihoodWorkspace(m)
    problem = MCMC(m;fixed_paths=Dict(i=>Event[] for i in 2:n)).problem
    for (a,b,sign) in ((old,new,1),(new,old,-1))
      d = HistoryDraw(a,NamedTuple(),nothing,replay(m,a))
      delta = Pathogen._propose_edit(work,problem,d,b).epidemic
      # The large competing hazard is present throughout. Changing
      # state halfway saves a focal cost of .5 in the forward direction.
      bystander = n == 1 ? 0. : -.25
      @test delta ≈ sign * (.5 + bystander)
      @test Pathogen._forward_difference(work,m,a,b,NamedTuple(),1,delta) ≈ sign * bystander
      next = Pathogen._path_accept(EditTestRNG(),work,problem,d,b,0.;forward_person=1)
      # log(.8) lies between -.25 and 0.
      @test (next.history === b) == (sign * bystander > log(.8))
      @test next.score ≈ replay(m,next.history)
    end
  end
end

@testset "Periodic checks rebuild declared pair rates independently" begin
  n = 128
  pop = Population(DataFrame(id=1:n))
  calls = Ref(0)
  function pair(p,x)
    calls[] += 1
    return p.b*x
  end
  level = LocalRate(pair,fill(0.01,n,n);parameters=:b)
  # Construct directly so the process snapshot does not copy the counter.
  model(rate) = EpidemicModel(ILM,DiseaseGraph(SI),pop,fill(:S,n),(0.,65.),
                                (infection=SourceRates(.2,rate),))
  m = model(level)
  h = History(m,[Event(i,:S=>:I,i) for i in 1:64])
  p = (b=.3,)
  study = InferenceProblem(m;parameters=p)
  draw = (history=h,parameters=p,sources=nothing)
  direct = Pathogen._fresh_history_score(study,draw)
  @test isfinite(sum(direct))
  @test calls[] > 1
  calls[] = 0
  for _ in 1:2
    @test Pathogen._fresh_history_score(study,draw;checkpoint=true) ≈ direct
  end
  @test calls[] == 2
  @test level.f.cache === nothing
  fit = MCMC(study)
  start = Pathogen.HistoryDraw(h,p,nothing,direct)
  calls[] = 0
  @test Pathogen._pilot_supported(fit,start;full=true)
  @test calls[] > 1
  calls[] = 0
  @test Pathogen._pilot_supported(fit,start;full=true,checkpoint=true)
  @test calls[] == 1
  @test level.f.cache === nothing
  @test !Pathogen._checked_incremental(m,h)
  @test Pathogen._checked_incremental(m,h;checkpoint=true)
  opaque = LocalRate((p,pop,i,j,s,k) -> p.b*.01)
  @test !Pathogen._checked_incremental(model(opaque),h;checkpoint=true)
end

@testset "An edited exit changes both acquisition rates in graph order" begin
  graph = DiseaseGraph([:S,:E,:I,:R], [
    Transition(:onset,:E,:I), Transition(:near,:S,:E; acquisition=true),
    Transition(:recover,:I,:R), Transition(:wane,:R,:S),
    Transition(:far,:S,:E; acquisition=true)
  ]; infectious=[:I])
  people = Population(DataFrame(id=1:4))
  # Supply the named rates in a different order. The two acquisition
  # edges have different types and the same endpoints.
  rates = (far=SourceRates(0.06, FactorizedRates(0.1,[2.,1.,1.,1.])),
           wane=0.3, near=SourceRates(0.2,fill(0.7,4,4)),
           recover=fill(0.5,4), onset=1.)
  m = EpidemicModel(ILM,graph,people,[:I,:S,:S,:S],(0.,4.),rates; changes=[1.1,2.2])
  a = History(m,[Event(1,:recover,0.8), Event(2,:near,0.9),
                 Event(2,:onset,1.7), Event(3,:far,2.1), Event(2,:recover,2.6)])
  b = retime(a,1,2.8)
  table = Pathogen._configure!(LikelihoodWorkspace(m).updates,m)
  for (left,right) in ((a,b),(b,a))
    changed = BitSet()
    delta = Pathogen._edit_delta(m,NamedTuple(),left,right,table,changed)
    @test changed == BitSet([1])
    @test delta ≈ replay(m,right).epidemic - replay(m,left).epidemic
  end

  # Coefficients at a shared event can vanish even when the total
  # hazard remains positive. Check both directions against a fresh table.
  weight(p,pop,i,j,states,period) = p.scale * period
  variable = merge(rates, (
    near=SourceRates(0.2,RateFormula(:beta) * LocalRate(weight; parameters=:scale)),
    far=SourceRates(0.06,RateFormula(:delta) * ones(4,4))))
  model = EpidemicModel(ILM,graph,people,m.initial,m.window,variable; changes=m.changes)
  p = (scale=0.7,beta=0.6,delta=0.1)
  for (left,right) in ((a,b),(b,a))
    profile = Pathogen._build_profile(nothing,model,left,p)
    patched = Pathogen._patch_statistics(profile,right,p)
    fresh = Pathogen._prepare_statistics(profile.models,right,p)
    @test patched.hazard ≈ fresh.hazard
    @test patched.exposure ≈ fresh.exposure
    row = only(findall(==((:beta,)),profile.basis.powers))
    col = only(findall(e -> e.transition == :near,right.events))
    @test patched.hazard[row,col] == (right === a ? 0. : p.scale)
  end
end

@testset "A shared jump on the last edge of a large graph" begin
  acquisitions = [Transition(Symbol(:cause,k),:S,:I; acquisition=true) for k in 1:32]
  graph = DiseaseGraph([:S,:I],[Transition(:recover,:I,:S); acquisitions]; infectious=[:I])
  names = Tuple(edge.name for edge in graph.transitions)
  rates = NamedTuple{names}((0.4, ntuple(k -> 0.01,31)..., SourceRates(0.5,ones(3,3))))
  model = EpidemicModel(ILM,graph,Population(DataFrame(id=1:3)),[:I,:S,:S],(0.,2.),rates)
  a = History(model,[Event(1,:recover,0.25), Event(2,:cause32,1.), Event(3,:cause1,1.5)])
  b = retime(a,1,1.25)
  table = Pathogen._configure!(LikelihoodWorkspace(model).updates,model)
  delta = Pathogen._edit_delta(model,NamedTuple(),a,b,table,BitSet())
  @test delta ≈ replay(model,b).epidemic - replay(model,a).epidemic
end
