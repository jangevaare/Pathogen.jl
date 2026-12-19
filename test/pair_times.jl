# Supply known continuous proposal and acceptance draws. In the linked
# examples the last acquisition always carries the marked link.
struct PairTimeTestRNG <: AbstractRNG
  tape::Vector{Float64}
end
Random.rand(rng::PairTimeTestRNG) = popfirst!(rng.tape)
Random.rand(::PairTimeTestRNG, links::Vector{Transmission}) = last(links)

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
  fit = MCMC(m; hidden=[1, 2], constraints=windows)
  problem = fit.problem
  gap, translation = PairTimeMove(:gap; width=1), PairTimeMove(:translate)
  direction = Pathogen._pair_time_direction(h, pair, :gap)
  @test direction == Dict(31 => 1, 3 => 1, 21 => -1, 44 => -1)
  @test Pathogen._pair_time_bounds(problem, h, pair, direction, gap.width) == (-0.5, 1.0)
  forward, correction = Pathogen._draw_pair_times(PairTimeTestRNG([0.75]), gap, problem, h, pair)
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
  shifted, correction = Pathogen._draw_pair_times(PairTimeTestRNG([0.25]), translation,
                                                  problem, h, pair)
  @test correction ≈ 0
  @test dates(shifted)[21] - dates(shifted)[31] ≈ old[21] - old[31]

  pinned = MCMC(m; hidden=[1, 2], constraints=[windows; EventWindow(1, :progress, 2.125; occurrence=2)])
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

function pair_time_fixture(family; reverse_weight=2.2)
  g = DiseaseGraph(SI)
  initial, window = [:S, :S, :I], (0.0, 2.0)
  rates = (infection=SourceRates(0.0, [0.0 2.5 0.0; 0.9 0.0 0.0; 1.0 1.4 0.0]),)
  prior = family === ILM ? nothing :
    TNPrior(zeros(3), [0.0 0.8 0.0; reverse_weight 0.0 0.0; 0.6 1.7 0.0])
  genetics = family === PhyloILM ?
    GeneticData(JC69(0.37), [SequenceSample(1, 1, 2.0, RNASeq("A")),
                            SequenceSample(2, 2, 2.0, RNASeq("C"))]) : nothing
  m = EpidemicModel(family, g, Population(DataFrame(id=1:3)), initial, window, rates;
                    tnprior=prior, genetics=genetics)
  # Include the event set and a continuous observation contribution.
  law = CallbackObservation((rng, h, p) -> nothing,
    (h, data, p) -> length(h) == 2 ? -0.25 * first(events_for(h, 1)).time : -Inf)
  fit = MCMC(m, law; hidden=[1, 2])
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
  move = PairTimeMove(:gap; linked=true, width=0.75)
  for family in (TNILM, PhyloILM)
    fit, old, (a, b, c) = pair_time_fixture(family)
    work = LikelihoodWorkspace(fit.problem.model)
    forward = PairTimeTestRNG([0.8, 0.25, 0.0])
    next = apply_move(forward, move, fit.problem, old, work)
    @test work.outcome === :accepted
    @test [e.time for e in next.history] == [0.75, 1.0]
    @test next.sources == [Transmission(b, c), Transmission(a, b)]
    @test next.score ≈ replay(fit, next)
    old_weight = pair_time_weight(family, 0.5, 1.25, true, true)
    new_weight = pair_time_weight(family, 0.75, 1.0, false, true)
    @test exp(sum(old.score)) ≈ old_weight
    @test exp(sum(next.score)) ≈ new_weight
    # One eligible mark among two acquisition links at either endpoint.
    # The only free parent is C. The reverse displacement density is
    # 1/1.5, whereas the forward displacement density is 1/1.25.
    acceptance = old_weight * 1.5 / (new_weight * 1.25)
    @test 0 < acceptance < 1
    for (u, outcome) in ((acceptance - 1e-4, :accepted), (acceptance + 1e-4, :rejected))
      reverse_rng = PairTimeTestRNG([1 / 6, 0.25, u])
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

  fit, draw, _ = pair_time_fixture(TNILM; reverse_weight=0.0)
  work = LikelihoodWorkspace(fit.problem.model)
  proposed = apply_move(PairTimeTestRNG([0.8, 0.25]), move, fit.problem, draw, work)
  @test proposed === draw
  @test work.outcome === :infeasible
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

@testset "Independent joint time and network integration" begin
  family = TNILM
  # Integrate the two order triangles without calling the package
  # likelihood. Measure calendar dates and both directions of the link.
  expected, mass = zeros(5), 0.0
  cells = 128
  for a_first in (false, true), direct in (false, true), i in 1:cells, j in 1:cells
    early = 2 * (i - 0.5) / cells
    late = early + (2 - early) * (j - 0.5) / cells
    weight = (2 - early) * pair_time_weight(family, early, late, a_first, direct)
    mass += weight
    for (k, quantity) in enumerate((a_first, early, late, a_first && direct, !a_first && direct))
      expected[k] += weight * quantity
    end
  end
  expected ./= mass

  for linked in (false, true)
    fit, _, (a, b, _) = pair_time_fixture(family)
    moves = (PairTimeMove(:translate; linked=linked), PairTimeMove(:gap; linked=linked),
             ResampleSources())
    iterate!(StableRNG(6147), fit, 10_000; moves=moves)
    draws = first(fit.markov_chains).draws
    measured = zeros(length(expected))
    for d in draws[1001:end]
      early, late = d.history.events
      for (k, quantity) in enumerate((early.individual == 1, early.time, late.time,
                                      Transmission(b, a) in d.sources, Transmission(a, b) in d.sources))
        measured[k] += quantity
      end
    end
    measured ./= length(draws) - 1000
    @test maximum(abs.(measured - expected)) < 0.045
    @test all(d -> d.score ≈ replay(fit, d), draws[1:181:end])
  end
end
