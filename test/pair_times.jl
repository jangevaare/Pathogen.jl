# Supply known continuous proposal and acceptance draws. In the linked
# examples the last acquisition always carries the marked link.
struct PairTimeTestRNG <: AbstractRNG
  tape::Vector{Float64}
end
Random.rand(rng::PairTimeTestRNG) = popfirst!(rng.tape)
Random.rand(::PairTimeTestRNG, links::Vector{Transmission}) = last(links)
Random.rand(::PairTimeTestRNG, ids::Vector{EpisodeID}) = last(ids)

# Between the common displacement and any source or acceptance draws
# there is one independent rounding offset per moved date.
time_tape(d, tail...; n=2) = PairTimeTestRNG([d; fill(0.5,n); Float64[tail...]])

@testset "Paired time geometry and path constraints" begin
  g = DiseaseGraph(:SEIRS)
  initial, window = [:S, :S, :E], (0.0, 5.0)
  m = EpidemicModel(ILM, g, Population(DataFrame(id=1:3)), initial, window,
                    (acquire=0.5, progress=1.0, recover=0.6, wane=0.4))
  h = History(g, initial, window, [
    Event(81, 1, :acquire, 0.25), Event(40, 1, :progress, 0.5),
    Event(5, 1, :recover, 0.75), Event(18, 1, :wane, 1.0),
    Event(31, 1, :acquire, 2.0), Event(3, 1, :progress, 2.125),
    Event(54, 1, :recover, 3.625),
    Event(21, 2, :acquire, 2.75), Event(44, 2, :progress, 3.0),
    Event(2, 2, :recover, 3.875), Event(10, 3, :progress, 2.25)])
  pair = (EpisodeID(2, 21), EpisodeID(1, 31))
  windows = [EventWindow(1, :acquire, 1.5, 3.25; occurrence=2),
             EventWindow(2, :progress, 1.75, 4.125)]
  fit = MCMC(m; fixed_paths=Dict(3=>events_for(h,3)), constraints=windows)
  problem = fit.problem
  gap, translation = PairTimeMove(:gap; width=1), PairTimeMove(:translate)
  direction = Pathogen._pair_time_direction(h, pair, :gap)
  @test direction == Dict(31 => 1, 3 => 1, 21 => -1, 44 => -1)
  @test Pathogen._pair_time_bounds(problem, h, pair, direction, gap.width) == (-0.5, 1.0)
  forward, correction = Pathogen._draw_pair_times(time_tape(0.75;n=4), gap, problem, h, pair)
  dates(h) = Dict(e.id => e.time for e in h)
  old, moved = dates(h), dates(forward)
  @test moved[21] < moved[31]
  @test moved[21] + moved[31] == old[21] + old[31]
  @test moved[3] - moved[31] == old[3] - old[31]
  @test moved[44] - moved[21] == old[44] - old[21]
  @test Pathogen._pair_time_direction(forward, reverse(pair), :gap) == direction
  @test correction ≈ log(1.5 / 1.625)
  @test Pathogen._pair_time_history(forward, direction, -0.625).events == h.events
  @test Pathogen._pair_time_history(h, direction, 0.5) === nothing
  @test all(moved[id] == old[id] for id in keys(old) if !haskey(direction, id))
  shifted, correction = Pathogen._draw_pair_times(time_tape(0.25;n=4), translation,
                                                  problem, h, pair)
  @test correction ≈ 0
  @test dates(shifted)[21] - dates(shifted)[31] ≈ old[21] - old[31]

  pinned = MCMC(m; fixed_paths=Dict(3=>events_for(h,3)), constraints=[windows; EventWindow(1, :progress, 2.125; occurrence=2)])
  @test first(Pathogen._draw_pair_times(PairTimeTestRNG(Float64[]), gap, pinned.problem, h, pair)) === nothing
  @test_throws ArgumentError PairTimeMove(:other)
  @test_throws ArgumentError PairTimeMove(:gap; width=0)

  # A total-only model can use the move in an ordinary fit.
  rng = StableRNG(1137)
  start!(rng, fit; history=h)
  iterate!(rng, fit, 50; moves=(translation, gap))
  draws = first(fit.markov_chains).draws
  @test any(d -> d.history.events != h.events, draws)
  @test all(d -> dates(d.history)[10] == old[10] && d.sources === nothing &&
                 d.score ≈ replay(fit, d), draws)
  @test all(==(:mh), move_diagnostics(fit).kind)
end

function pair_time_fixture(family; reverse_weight=2.2, competing=false)
  g = DiseaseGraph(SI)
  initial, window = [:S, :S, :I], (0.0, 2.0)
  # Split some pressure from C into an external source with the same
  # prior weight. This changes who infected the first case but preserves
  # the epidemic term and the probability of the marked direct link.
  spark = competing ? [.75,.28,0.] : zeros(3)
  weights = [0.0 2.5 0.0; 0.9 0.0 0.0; 1.0 1.4 0.0]
  weights[3,:] .-= spark
  rates = (infection=SourceRates(spark, weights),)
  prior = family === ILM ? nothing :
    TransmissionNetworkPrior([.6,1.7,0.], [0.0 0.8 0.0; reverse_weight 0.0 0.0; 0.6 1.7 0.0])
  genetics = family === PhyloILM ?
    GeneticData(JC69(0.37), [SequenceSample(1, 1, 2.0, RNASeq("A")),
                            SequenceSample(2, 2, 2.0, RNASeq("C"))]) : nothing
  m = EpidemicModel(family, g, Population(DataFrame(id=1:3)), initial, window, rates;
                    tnprior=prior, genetics=genetics)
  # Include the event set and a continuous observation contribution.
  law = CallbackObservation((rng, h, p) -> nothing,
    (h, data, p) -> length(h) == 2 ? -0.25 * first(events_for(h, 1)).time : -Inf)
  fit = MCMC(m, law; fixed_paths=Dict(3=>Event[]))
  h = History(g, initial, window, [Event(101, 1, :infection, 0.5), Event(92, 2, :infection, 1.25)])
  a, b, c = EpisodeID(1, 101), EpisodeID(2, 92), EpisodeID(3, 0)
  links = family === ILM ? nothing : [Transmission(a, c), Transmission(b, a)]
  start!(StableRNG(529), fit; history=h, sources=links)
  return fit, first(fit.markov_chains).current, (a, b, c)
end

# Independent complete target calculation. For each order write down
# the two jumps, the survival in both intervals, the observation,
# and the normalized parent weights with the unequal network prior.
function pair_time_weight(family, early, late, a_first, direct)
  first_rate, other, contact, shared, arrow = a_first ?
    (1.0, 1.4, 2.5, 1.4 * 1.7, 2.5 * 0.8) : (1.4, 1.0, 0.9, 1.0 * 0.6, 0.9 * 2.2)
  second_rate = other + contact
  survival = exp(-2.4 * early - second_rate * (late - early))
  observe = exp(-0.25 * (a_first ? early : late))
  parent = (direct ? arrow : shared) / (arrow + shared)
  ancestor = direct ? late : early
  genetic = family === PhyloILM ? (1 - exp(-0.37 * (4 - 2 * ancestor))) / 16 : 1.0
  return first_rate * second_rate * survival * observe * parent * genetic
end

@testset "Marked links, reverse support and exact correction" begin
  for family in (TNILM, PhyloILM), focus in (nothing, (2,1))
    move = PairTimeMove(:gap; linked=true, width=0.75, pair=focus)
    fit, old, (a, b, c) = pair_time_fixture(family; competing=family === TNILM)
    work = LikelihoodWorkspace(fit.problem.model)
    # The free parent C is selected with probability 1/4 when A is
    # first and 4/5 when B is first. Draw C in both directions.
    tape(x,u) = family === TNILM ? time_tape(x,0.85,u) : time_tape(x,u)
    forward = tape(0.8,0.0)
    next = apply_move(forward, move, fit.problem, old, work)
    @test work.outcome === :accepted
    @test [e.time for e in next.history] == [0.75, 1.0]
    @test next.sources == [Transmission(b, c), Transmission(a, b)]
    @test next.score ≈ replay(fit, next)
    old_weight = pair_time_weight(family, 0.5, 1.25, true, true)
    new_weight = pair_time_weight(family, 0.75, 1.0, false, true)
    @test exp(sum(old.score)) ≈ old_weight * (family === TNILM ? 1/4 : 1.)
    @test exp(sum(next.score)) ≈ new_weight * (family === TNILM ? 4/5 : 1.)
    # Only the free parent probabilities cancel with their proposal
    # terms. Pair selection is symmetric. The reverse displacement
    # density is 1/1.5 and the forward density is 1/1.25.
    acceptance = old_weight * 1.5 / (new_weight * 1.25)
    @test 0 < acceptance < 1
    for (u, outcome) in ((acceptance - 1e-4, :accepted), (acceptance + 1e-4, :rejected))
      reverse_rng = tape(1 / 6,u)
      back = apply_move(reverse_rng, move, fit.problem, next, work)
      @test work.outcome === outcome
      if outcome === :accepted
        @test back.history.events == old.history.events
        @test back.sources == old.sources
        @test back.score ≈ old.score
      else
        @test back === next
      end
    end
  end

  move = PairTimeMove(:gap; linked=true, width=0.75)
  fit, draw, _ = pair_time_fixture(TNILM; reverse_weight=0.0)
  work = LikelihoodWorkspace(fit.problem.model)
  proposed = apply_move(time_tape(0.8,0.25), move, fit.problem, draw, work)
  @test proposed === draw
  @test work.outcome === :infeasible
end

@testset "Genetic pairs keep outside evidence and reverse both links" begin
  g = DiseaseGraph(SI)
  initial = [:S,:S,:I,:I,:S]
  samples = [SequenceSample(i,i,2.,RNASeq(i == 1 ? "A" : "C")) for i in (1,2,5)]
  m = EpidemicModel(PhyloILM,g,Population(DataFrame(id=1:5)),initial,(0.,2.),
        (infection=SourceRates(.2,fill(.3,5,5)),);genetics=GeneticData(JC69(.37),samples))
  a,b,c,e = EpisodeID(1,1), EpisodeID(2,2), EpisodeID(3,0), EpisodeID(5,5)
  move = PairTimeMove(:gap;linked=true,width=.75)
  work = LikelihoodWorkspace(m)
  for t in (.9,1.75)
    h = History(g,initial,m.window,[Event(1,1,:infection,.5),Event(2,2,:infection,1.25),
                                    Event(5,5,:infection,t)])
    fit = MCMC(m)
    links = [Transmission(e,a),Transmission(a,c),Transmission(b,a)]
    start!(StableRNG(17),fit;history=h,sources=links)
    draw = first(fit.markov_chains).current
    next = apply_move(time_tape(.8,0.),move,fit.problem,draw,work)
    if t < 1.
      # Moving A to 1.0 leaves its child at 0.9 without its source.
      @test next === draw && work.outcome === :infeasible
    else
      @test next.sources == [Transmission(e,a),Transmission(b,c),Transmission(a,b)]
      @test next.score ≈ replay(fit,next)
      back = apply_move(time_tape(1/6,0.),move,fit.problem,next,work)
      @test back.sources == links && back.history.events == h.events
      @test back.score ≈ replay(fit,draw)
    end
  end
end

@testset "Pair selection with temporary sources" begin
  fit, draw, _ = pair_time_fixture(ILM)
  work = LikelihoodWorkspace(fit.problem.model)
  move = PairTimeMove(:gap; linked=true)
  @test_throws ArgumentError apply_move(StableRNG(3), move, fit.problem, draw, work)
  iterate!(StableRNG(1163), fit, 64; moves=(WithSources(move),))
  draws = first(fit.markov_chains).draws
  @test Set(first(d.history).individual for d in draws) == Set([1, 2])
  @test all(d -> d.sources === nothing && d.score ≈ replay(fit, d), draws)
end

@testset "Compose a paired move with uncertain occurrence" begin
  g, initial, window = DiseaseGraph(SI), [:S, :S], (0.0, 2.0)
  m = EpidemicModel(ILM, g, Population(DataFrame(id=1:2)), initial, window, (infection=0.5,))
  fit = MCMC(m)
  rng = StableRNG(811)
  start!(rng, fit; history=History(g, initial, window))
  iterate!(rng, fit, 64; moves=(ResamplePath(), PairTimeMove(:translate), PairTimeMove(:gap)))
  draws = first(fit.markov_chains).draws
  @test Set(length(d.history) for d in draws) == Set(0:2)
  @test all(d -> d.score ≈ replay(fit, d), draws)
  @test all(>(0), move_diagnostics(fit).accepted)
end

@testset "Ill-conditioned translations cannot silently change a gap" begin
  h = History(DiseaseGraph(SI),[:S,:S],(-100.,2.e16),
              [Event(1,1,:infection,1.),Event(2,2,:infection,2.)])
  dir = Dict(1=>1,2=>1)
  @test Pathogen._pair_time_history(h,dir,1.e16) === nothing
  @test Pathogen._pair_time_history(h,dir,0.5) !== nothing
  @test Pathogen._random_acquisition_pair(StableRNG(42),h,[2]) === nothing
  h = History(DiseaseGraph(SI),[:S,:S],(0.,2.e14),
              [Event(1,1,:infection,1.e8),Event(2,2,:infection,1.e8+0.03)])
  @test Pathogen._pair_time_history(h,dir,1.e14) === nothing
  @test Pathogen._pair_time_history(h,dir,0.5) !== nothing
  # The opposite-direction variant must preserve a small midpoint.
  h = History(DiseaseGraph(SI),[:S,:S],(-2.e14,2.e14),
              [Event(1,1,:infection,1.e8),Event(2,2,:infection,-1.e8+0.03)])
  @test Pathogen._pair_time_history(h,Dict(1=>1,2=>-1),1.e14) === nothing
end

@testset "A rounded shift must have reverse support" begin
  g, initial, window = DiseaseGraph(SI), [:S, :S], (0.0, 2.0)
  m = EpidemicModel(ILM, g, Population(DataFrame(id=1:2)), initial, window, (infection=0.5,))
  h = History(g, initial, window, [Event(1,1,:infection,1.), Event(2,2,:infection,1.5)])
  pair = (EpisodeID(1, 1), EpisodeID(2, 2))
  selected = Pathogen._episode_events(h, pair)
  width = 2eps(1.)
  p = MCMC(m; constraints=[EventWindow(1,:infection,0.5,1.0+width)]).problem
  move = PairTimeMove(:translate; width=width)
  # 1.75 ulps rounds to the window endpoint. A one-ulp move is reversible.
  for (u, blocked) in ((0.9375,true), (0.75,false))
    @test (first(Pathogen._draw_pair_times(time_tape(u),move,p,h,pair)) === nothing) == blocked
    @test (first(Pathogen._draw_translation(time_tape(u),p,h,selected,width)) === nothing) == blocked
  end
end

@testset "Moving between different date precisions" begin
  # The same continuous time density covers twice as much time per
  # stored date above 2 as just below it. Translating four equally
  # spaced points in a cell near 2.5 splits them evenly across two cells
  # near 1.75. Each of those cells returns to the original date.
  # At 1.75 the midpoint between two dates can be reached by a
  # displacement smaller than 1 in magnitude from a date near 2.5.
  x = 2.5
  d = nextfloat(-0.75)
  targets = Float64[]
  for u in (-0.375,-0.125,0.125,0.375)
    y,v = Pathogen._move_date(x,d,u*eps(x))
    back,w = Pathogen._move_date(y,-d,v)
    @test back == x && w == u*eps(x)
    push!(targets,y)
  end
  @test targets == [1.75,1.75,nextfloat(1.75),nextfloat(1.75)]
end

@testset "An epoch offset cannot hide a missing inverse displacement" begin
  t = 2.0^30
  tick = eps(t)
  g = DiseaseGraph(SI)
  h = History(g,[:S,:S],(t-200.,t+200.),
              [Event(1,1,:infection,nextfloat(t-100.)),Event(2,2,:infection,t)])
  m = EpidemicModel(ILM,g,Population(DataFrame(id=1:2)),h.initial,h.window,(infection=0.5,))
  problem = MCMC(m).problem
  pair = (EpisodeID(1,1),EpisodeID(2,2))
  move = PairTimeMove(:translate; width=2tick)
  # The first date moves by 1.5 ticks and the other by one. A reverse
  # step must exceed 1.25 ticks for one and be at most 1.25 for the other.
  a,_ = Pathogen._draw_pair_times(time_tape(27/32),move,problem,h,pair)
  @test a === nothing
  # A common one-tick displacement, and its inverse, remain available.
  b,_ = Pathogen._draw_pair_times(time_tape(0.75),move,problem,h,pair)
  @test b !== nothing
  c,_ = Pathogen._draw_pair_times(time_tape(0.25),move,problem,b,pair)
  @test c.events == h.events

  # With a much wider displacement the rounding error can be small
  # compared with both the displacement and the dates. The reverse
  # offsets restore both original times even across the change of spacing.
  wide = PairTimeMove(:translate; width=32.)
  d = 16 + 11tick/8
  u = (32+d)/64
  rng = PairTimeTestRNG([u,0.5,1/3])
  shifted,w = Pathogen._draw_pair_times(rng,wide,problem,h,pair)
  @test [e.time - f.time for (e,f) in zip(shifted,h)] == [16+1.5tick,16+tick]
  @test shifted.events[2].time - d != t
  rng = PairTimeTestRNG([1-u,0.25,0.875])
  restored,rw = Pathogen._draw_pair_times(rng,wide,problem,shifted,pair)
  @test restored.events == h.events
  @test w == -rw
end

@testset "Keep the people in a comparison fixed when order changes" begin
  @test_throws ArgumentError ReverseTransmission(pair=(2,2))
  @test_throws ArgumentError PairTimeMove(:translate; pair=(0,2))
  for family in (TNILM,PhyloILM)
    fit, old, (a,b,c) = pair_time_fixture(family)
    work = LikelihoodWorkspace(fit.problem.model)
    flip = ReverseTransmission(pair=(2,1))
    next = apply_move(PairTimeTestRNG([0.]), flip, fit.problem, old, work)
    @test first(next.history).individual == 2
    @test next.score ≈ replay(fit,next)
    back = apply_move(PairTimeTestRNG([0.]), flip, fit.problem, next, work)
    @test back.history.events == old.history.events
    @test back.sources == old.sources
    @test back.score ≈ old.score
    # Two acquisitions without their own direct link must stay put.
    unlinked = [Transmission(a,c),Transmission(b,c)]
    h,p = old.history, old.parameters
    alternate = HistoryDraw(h,p,unlinked,replay(fit.problem.model,h,p;sources=unlinked,
                            law=fit.problem.law, data=fit.problem.data))
    @test apply_move(PairTimeTestRNG(Float64[]), flip, fit.problem, alternate, work) === alternate
    @test work.outcome === :infeasible
  end
  # Draw across all the acquisitions of each person before checking links.
  h = History(DiseaseGraph(:SIS),[:S,:S,:S],(0.,4.),[
        Event(3,1,:acquire,1.), Event(8,1,:recover,2.), Event(9,2,:acquire,2.5),
        Event(4,1,:acquire,3.)])
  rng = PairTimeTestRNG(Float64[])
  @test Pathogen._person_episodes(rng,h,(1,2)) == (EpisodeID(1,4),EpisodeID(2,9))
  @test Pathogen._person_episodes(rng,h,(2,3)) === nothing
  @test_throws ArgumentError Pathogen._person_episodes(rng,h,(1,4))
end

@testset "A focused reversal chooses among recurrent episodes" begin
  g = DiseaseGraph(:SIS)
  rates = (acquire=SourceRates(0.4,[0. 0.8; 0.8 0.]), recover=0.3)
  m = EpidemicModel(TNILM,g,Population(DataFrame(id=1:2)),[:S,:S],(0.,8.),rates)
  h = History(g,m.initial,m.window,[
    Event(1,1,:acquire,1.), Event(2,2,:acquire,1.5),
    Event(3,1,:recover,2.5), Event(4,2,:recover,3.),
    Event(5,1,:acquire,3.5), Event(6,2,:acquire,4.5),
    Event(7,1,:recover,6.), Event(8,2,:recover,7.)])
  a,b,c,d = EpisodeID(1,1),EpisodeID(2,2),EpisodeID(1,5),EpisodeID(2,6)
  z = [Transmission(a,nothing),Transmission(b,a),Transmission(c,nothing),Transmission(d,c)]
  fit = MCMC(m)
  start!(StableRNG(8),fit;history=h,sources=z)
  draw = first(fit.markov_chains).current
  work = LikelihoodWorkspace(m)
  flip = ReverseTransmission(pair=(1,2))
  # The test stream selects the last episode of each person. The
  # selector has probability 1/4 of this choice in both directions.
  change(x) = apply_move(PairTimeTestRNG([0.]),flip,fit.problem,x,work)
  next = change(draw)
  @test next.history.events[1:4] == h.events[1:4]
  @test next.sources == [z[1],z[2],Transmission(d,nothing),Transmission(c,d)]
  @test next.score ≈ replay(fit,next)
  back = change(next)
  @test back.history.events == h.events && back.sources == z
  @test back.score ≈ draw.score
  @test_throws ArgumentError Pathogen._select_link(StableRNG(8),History(g,m.initial,m.window),
                                                   Transmission[],(1,3))
end

@testset "A reversal cannot round away a latent period" begin
  g, T = DiseaseGraph(:SEIRS), 2.0^53
  h = History(g,[:S,:S],(0.,T+8.),[Event(1,1,:acquire,1.), Event(2,1,:progress,3.9),
                                      Event(3,2,:acquire,T), Event(4,2,:progress,T+2.)])
  a,b = EpisodeID(1,1),EpisodeID(2,3)
  z = [Transmission(a,nothing),Transmission(b,a)]
  selected = Pathogen._episode_events(h,(a,b))
  # The offset 2.9 would round to 2, putting onset at 3 on return.
  @test first(Pathogen._reverse_episodes(h,z,z[2],selected)) === nothing
end
