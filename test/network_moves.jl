operator_dates(h) = Dict(e.id => e.time for e in h)
operator_parents(links) = Dict(l.child => l.source for l in links)

function operator_try(move, fit, draw, seed, attempts=32)
  rng = StableRNG(seed)
  work = Pathogen.LikelihoodWorkspace(fit.problem.model)
  return [apply_move(rng, move, fit.problem, draw, work) for _ in 1:attempts]
end

function reversal_fixture(late_onset)
  graph = DiseaseGraph([:S, :E, :I, :R],
    [Transition(:acquire, :S, :E; acquisition=true), Transition(:onset, :E, :I),
     Transition(:recover, :I, :R)]; infectious=[:I])
  initial = fill(:S, 4)
  pop = Population(DataFrame(id=1:4))
  rates = (acquire=SourceRates(0.5, fill(0.5, 4, 4)), onset=0.6, recover=0.4)
  m = EpidemicModel(TNILM, graph, pop, initial, (0, 5), rates)
  h = History(graph, initial, m.window,
    [Event(11, 1, :acquire, 0.5), Event(12, 1, :onset, 0.75), Event(13, 1, :recover, 3.0),
     Event(21, 2, :acquire, 1.5), Event(22, 2, :onset, late_onset), Event(23, 2, :recover, 4.0),
     Event(31, 3, :acquire, 1.0), Event(32, 3, :onset, 1.25),
     Event(41, 4, :acquire, 2.5), Event(42, 4, :onset, 2.75)])
  a, b, c, d = (EpisodeID(i, 10i+1) for i in 1:4)
  links = [Transmission(a, nothing), Transmission(c, a), Transmission(b, a), Transmission(d, a)]
  return MCMC(m), h, links, a, b, c, d
end

@testset "Linked shifts and reversal of latent episode paths" begin
  fit, h, links, a, b, c, d = reversal_fixture(1.75)
  draw = operator_draw(fit, h, links)
  times = operator_dates(h)
  group = Pathogen._episode_events(h, (a, b))
  moved = Pathogen._translated_history(h, group, 0.125)
  @test all(operator_dates(moved)[e.id] - e.time == (haskey(group, e.id) ? 0.125 : 0.0) for e in h)
  @test Pathogen._translated_history(moved, group, -0.125).events == h.events
  @test isfinite(sum(replay(fit, HistoryDraw(moved, draw.parameters, links, draw.score))))
  # This translation makes the parent latent at the outside child's acquisition.
  unsupported = Pathogen._translated_history(h, group, 0.375)
  @test replay(fit, HistoryDraw(unsupported, draw.parameters, links, draw.score)).source == -Inf

  draws = operator_try(LinkedShift(0.18), fit, draw, 19551)
  @test any(draws) do next
    dates = operator_dates(next.history)
    δ = dates[11] - times[11]
    !iszero(δ) && dates[21] - times[21] ≈ δ && dates[31] == times[31]
  end
  @test all(next -> next.sources == links && operator_scores_match(next.score, replay(fit, next)), draws)

  chosen = first(l for l in links if l.child === b)
  reversed, revised = Pathogen._reverse_episodes(h, links, chosen, group)
  @test operator_parents(revised) == Dict(b => nothing, a => b, c => b, d => a)
  @test operator_dates(reversed)[21] == times[11]
  @test operator_dates(reversed)[11] == times[21]
  @test operator_dates(reversed)[22] - operator_dates(reversed)[21] == times[22] - times[21]
  inverse, restored = Pathogen._reverse_episodes(reversed, revised,
      first(l for l in revised if l.child === a), group)
  @test inverse.events == h.events
  @test restored == links
  draws = operator_try(ReverseTransmission(), fit, draw, 19552)
  @test any(next -> next.history.events == reversed.events && next.sources == revised, draws)
  @test all(next -> operator_scores_match(next.score, replay(fit, next)), draws)

  fit, later, links, a, b, _, _ = reversal_fixture(2.125)
  draw = operator_draw(fit, later, links)
  chosen = first(l for l in links if l.child === b)
  selected = Pathogen._episode_events(later, (a, b))
  unsupported, revised = Pathogen._reverse_episodes(later, links, chosen, selected)
  @test replay(fit, HistoryDraw(unsupported, draw.parameters, revised, draw.score)).source == -Inf
  seed = first(k for k in 1:40 if rand(StableRNG(k), links) === chosen)
  @test first(operator_try(ReverseTransmission(), fit, draw, seed, 1)) === draw
end

@testset "Changes count transmission assignments, independent of storage order" begin
  pop = Population(DataFrame(id=1:2))
  m = EpidemicModel(TNILM, SI, pop, [:S,:S], (0,3),
                    (infection=SourceRates(1.0, zeros(2,2)),))
  h = History(m.graph, m.initial, m.window,
              [Event(1,1,:infection,1.0), Event(2,2,:infection,2.0)])
  links = [Transmission(EpisodeID(i,i), nothing) for i in 2:-1:1]
  fit = MCMC(m)
  start!(StableRNG(57), fit; history=h, sources=links)
  iterate!(fit, 1; moves=(ResampleSources(),))
  @test first(move_diagnostics(fit).changed) == 0
  draw = first(fit.markov_chains).current
  relabelled = History(m.graph, m.initial, m.window,
                       [Event(3,1,:infection,1.0), Event(4,2,:infection,2.0)])
  nextlinks = [Transmission(EpisodeID(i,i+2), nothing) for i in 1:2]
  next = HistoryDraw(relabelled, draw.parameters, nextlinks, draw.score)
  @test !Pathogen._state_changed(draw, next)
  @test !Pathogen._state_changed(draw, HistoryDraw(h, draw.parameters, links, draw.score))
end

@testset "Conditional order-and-source stationary distribution" begin
  pop = Population(DataFrame(id=1:3))
  graph = DiseaseGraph(:SIS)
  rates = (acquire=SourceRates(0.0, [0.0 99.0 0.0; 99.0 0.0 0.0; 1.0 1.0 0.0]),
           recover=0.5)
  m = EpidemicModel(TNILM, graph, pop, [:S, :S, :I], (0, 3), rates)
  a, b, c = EpisodeID(1, 11), EpisodeID(2, 21), EpisodeID(3, 0)
  h = History(graph, m.initial, m.window, [Event(11, 1, :acquire, 1.0), Event(21, 2, :acquire, 2.0)])
  direct = [Transmission(a, c), Transmission(b, a)]
  matched, other = Pathogen._reverse_episodes(h, direct, last(direct),
                                              Pathogen._episode_events(h, (a, b)))
  separate = [Transmission(a, c), Transmission(b, c)]
  logweights = [sum(replay(m, hist; sources=links)) for (hist, links) in
                ((h, direct), (h, separate), (matched, other), (matched, separate))]
  w = exp.(logweights .- maximum(logweights))
  w ./= sum(w)
  @test w ≈ [0.495, 0.005, 0.495, 0.005]
  # A direct source draw can reverse if it chooses the later acquisition.
  # Both assignments from C give no eligible reversal.
  reversal = [0.5 0.0 0.5 0.0; 0.0 1.0 0.0 0.0; 0.5 0.0 0.5 0.0; 0.0 0.0 0.0 1.0]
  redraw = [0.99 0.01 0.0 0.0; 0.99 0.01 0.0 0.0; 0.0 0.0 0.99 0.01; 0.0 0.0 0.99 0.01]
  @test reversal' * w ≈ w
  @test (reversal * redraw)' * w ≈ w
end

function subtree_fixture(family)
  graph = DiseaseGraph([:available, :transmitting],
     [Transition(:acquire, :available, :transmitting; acquisition=true),
      Transition(:clear, :transmitting, :available)]; infectious=[:transmitting])
  pop = Population(DataFrame(id=1:6))
  initial = [:available, :available, :transmitting, :transmitting, :available, :transmitting]
  rates = (acquire=SourceRates(0.4, fill(0.6, 6, 6)), clear=0.5)
  samples = [SequenceSample(101, 1, 1.0, RNASeq("AAAAAA")),
             SequenceSample(102, 1, 2.625, RNASeq("AACCAA")),
             SequenceSample(103, 5, 3.25, RNASeq("AACGAA")),
             SequenceSample(104, 3, 1.0, RNASeq("AGAAUA")),
             SequenceSample(105, 4, 0.75, RNASeq("UUACGA"))]
  genetic = family === PhyloILM ? GeneticData(JC69(0.7), samples) : nothing
  m = EpidemicModel(family, graph, pop, initial, (0, 4.5), rates; genetics=genetic)
  h = History(graph, initial, m.window,
    [Event(11, 1, :acquire, 0.5), Event(12, 1, :clear, 1.75),
     Event(21, 2, :acquire, 1.25), Event(22, 2, :clear, 3.5),
     Event(13, 1, :acquire, 2.25), Event(14, 1, :clear, 3.75),
     Event(41, 4, :clear, 1.0625), Event(51, 5, :acquire, 2.75), Event(61, 6, :clear, 1.125)])
  a, b, a2, e = EpisodeID(1,11), EpisodeID(2,21), EpisodeID(1,13), EpisodeID(5,51)
  links = [Transmission(a, nothing), Transmission(b, a), Transmission(a2, b), Transmission(e, a2)]
  window = EventWindow(1, :acquire, 2.0, 2.75; occurrence=2)
  return MCMC(m; constraints=[window]), h, links, a, b, a2, e
end

@testset "Subtree proposals preserve episode links and use reverse counts" begin
  fit, h, links, a, b, a2, e = subtree_fixture(TNILM)
  m = fit.problem.model
  draw = operator_draw(fit, h, links)
  subtree = Pathogen._transmission_subtree(links, b)
  @test subtree == Set([b, a2, e])
  selected = Pathogen._episode_events(h, subtree)
  @test Set(keys(selected)) == Set([21, 22, 13, 14, 51])
  shift = -0.21875
  moved = Pathogen._translated_history(h, selected, shift)
  @test Pathogen._translated_history(moved, selected, -shift).events == h.events
  @test Pathogen._translation_bounds(fit.problem, h, selected, 0.4) == (-0.25, 0.4)
  @test Pathogen._translation_bounds(fit.problem, moved, selected, 0.4) == (-0.03125, 0.4)
  # At this exact lower bound every nonzero forward shift would
  # require landing on an excluded endpoint in the reverse move.
  at_limit = Pathogen._translated_history(h, selected, -0.25)
  @test first(Pathogen._translation_bounds(fit.problem, at_limit, selected, 0.4)) == 0
  @test first(Pathogen._draw_translation(StableRNG(58), fit.problem, at_limit,
                                        selected, 0.4)) === nothing
  parent = EpisodeID(4,0)
  forward = Pathogen._subtree_parents(m, moved, draw.parameters, b, subtree, a)
  reverse = Pathogen._subtree_parents(m, h, draw.parameters, b, subtree, parent)
  @test Set(forward) == Set([nothing, EpisodeID(3,0), parent, EpisodeID(6,0)])
  @test Set(reverse) == Set([nothing, a, EpisodeID(3,0)])
  @test all(parent -> !(parent in subtree), forward)
  revised = copy(links)
  revised[2] = Transmission(b, parent)
  @test isfinite(sum(replay(fit, HistoryDraw(moved, draw.parameters, revised, draw.score))))
  revised[2] = Transmission(b, a2)
  @test replay(fit, HistoryDraw(moved, draw.parameters, revised, draw.score)).source == -Inf

  for (move, seed) in ((SubtreeMove(), 19553), (SubtreeMove(width=0.35), 19554))
    draws = operator_try(move, fit, draw, seed)
    @test any(draws) do next
      parent = operator_parents(next.sources)[b]
      parent !== a && (next.history.events != h.events) == (move.width > 0)
    end
    @test all(next -> operator_scores_match(next.score, replay(fit, next)), draws)
  end
end

@testset "Translate related episodes together without requiring reattachment" begin
  for family in (TNILM, PhyloILM)
    fit, h, links, a, b, a2, e = subtree_fixture(family)
    draw = operator_draw(fit, h, links)
    draws = operator_try(LinkedShift(0.2; descendants=true), fit, draw, 715, 32)
    @test all(d -> d.sources == links && operator_scores_match(d.score, replay(fit, d)), draws)
    # The link B₁ → A₂ chooses B₁ as root. A₂ and its own child
    # follow B₁, but the first episode of A stays where it was.
    old = operator_dates(h)
    @test any(draws) do d
      dates = operator_dates(d.history)
      delta = dates[b.id] - old[b.id]
      delta != 0 && dates[a.id] == old[a.id] && dates[12] == old[12] &&
        all(id -> isapprox(dates[id] - old[id], delta; atol=1e-14),
            (22, a2.id, 14, e.id)) &&
        (family === TNILM || d.score.genetic != draw.score.genetic)
    end
  end
end

# Select a specified root and parent and supply the continuous proposal
# and acceptance draws. This tests the same rare reattachment on every RNG.
struct SubtreeTestRNG <: AbstractRNG
  root::Int
  source::EpisodeID
  draws::Vector{Float64}
end
Random.rand(rng::SubtreeTestRNG) = popfirst!(rng.draws)
Random.rand(rng::SubtreeTestRNG, indices::Base.OneTo{Int}) = indices[rng.root]
function Random.rand(rng::SubtreeTestRNG, parents::Vector{Union{Nothing,EpisodeID}})
  return parents[findfirst(==(rng.source), parents)]
end

@testset "Genetic correction for time and subtree moves" begin
  fit, h, links, a, b, a2, e = subtree_fixture(PhyloILM)
  draw = operator_draw(fit, h, links)
  @test Pathogen._move_kind(EventTimeGibbs(), fit.problem) === :mh
  timed = operator_try(EventTimeGibbs(), fit, draw, 19555, 48)
  @test any(next -> next.history.events != h.events && next.score.genetic != draw.score.genetic, timed)
  @test all(next -> next.sources == links && operator_scores_match(next.score, replay(fit, next)), timed)
  # Move B and its two descendants back 0.21875 and attach B to the
  # fourth person, just before they clear infection. Five dates move.
  move = SubtreeMove(width=0.4)
  parent = EpisodeID(4,0)
  forward(u) = SubtreeTestRNG(2, parent, [0.03125/0.65; fill(0.5,5); u])
  backward(u) = SubtreeTestRNG(2, a, [0.25/0.43125; fill(0.5,5); u])
  work = LikelihoodWorkspace(fit.problem.model)
  next = apply_move(forward(0.), move, fit.problem, draw, work)
  @test work.outcome === :accepted
  @test operator_dates(next.history)[b.id] == 1.03125
  p = operator_parents(next.sources)
  @test p[b] === parent && p[a2] === b && p[e] === a2
  @test next.score.genetic != draw.score.genetic
  @test operator_scores_match(next.score, replay(fit, next))
  back = apply_move(backward(0.), move, fit.problem, next, work)
  @test back.sources == links && back.history.events == h.events
  @test operator_scores_match(back.score, draw.score)

  # Use fresh scores and the interval lengths and parent counts
  # established above. Probe either side of the smaller acceptance
  # probability to detect a missing or inverted correction.
  ratio = exp(sum(replay(fit,next)) - sum(replay(fit,draw))) * (0.65/0.43125) * (4/3)
  threshold = min(ratio,1/ratio)
  @test 0 < threshold < 1
  proposal, old = ratio < 1 ? (forward, draw) : (backward, next)
  for (u, expected) in ((threshold*0.9999, :accepted), (threshold+(1-threshold)*0.0001, :rejected))
    result = apply_move(proposal(u), move, fit.problem, old, work)
    @test work.outcome === expected
    @test operator_scores_match(result.score, replay(fit, result))
    @test (result === old) == (expected === :rejected)
  end
end

@testset "Temporary sources change marginalized dates" begin
  fit, h, _, _, _, _, _ = subtree_fixture(ILM)
  draw = operator_draw(fit, h)
  updated = operator_try(WithSources(LinkedShift(0.22)), fit, draw, 19557)
  @test any(next -> next.history.events != h.events, updated)
  @test all(next -> next.sources === nothing && next.score.source == 0 &&
                   operator_scores_match(next.score, replay(fit, next)), updated)
end

@testset "Timed edits cannot split a tie that the reverse move would reject" begin
  g = DiseaseGraph(SIR)
  h = History(g, [:S,:S,:I], (0,4), [Event(1,1,:infection,1.0),
              Event(2,2,:infection,2.0), Event(3,3,:removal,2.0)]; ties=:course)
  a, b = EpisodeID(1,1), EpisodeID(2,2)
  links = [Transmission(a, nothing), Transmission(b, a)]
  pair = Pathogen._episode_events(h, (a,b))
  @test Pathogen._translated_history(h, pair, -0.25) === nothing
  @test Pathogen._translated_history(h, Pathogen._episode_events(h, (b,)), -0.25) === nothing
  @test first(Pathogen._reverse_episodes(h, links, last(links), pair)) === nothing
  @test Pathogen._time_edit(h, h.events[2], 1.5) === nothing
  @test Pathogen._time_edit(h, first(h), 1.5) !== nothing
  @test Pathogen._translated_history(h, Pathogen._episode_events(h, (a,)), 0.125) !== nothing
end
