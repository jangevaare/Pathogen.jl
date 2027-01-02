module HistoryEquivalenceTests

using Pathogen, Random, Test
using DataFrames, Distributions, PhyloModels, Statistics
import Pathogen: simulate!, DiseaseGraph, Transition, LikelihoodWorkspace, HistoryScore, replay


const sparks = (0.25, 0.5, 0.125, 0.125)
const susceptibility = (2.0, 1.0, 0.5, 0.25)
const shedding = (1.0, 3.0, 0.0, 2.0)
const recovery = (0.5, 0.75)
const period_multiplier = (1.0, 2.0)
const change = 1.5
const followup = (0.0, 3.0)

function independent_sis_score(initial, jumps, scale)
  states = copy(initial)
  boundaries = sort!(unique!([followup[1]; [j[1] for j in jumps]; change; followup[2]]))
  score = 0.0
  for (left, right) in zip(boundaries[1:end-1], boundaries[2:end])
    period = left < change ? 1 : 2
    hazards = zeros(length(initial))
    for i in eachindex(states)
      if states[i] === :susceptible
        hazards[i] = sparks[i] * period_multiplier[period]
        for j in eachindex(states)
          if j != i && states[j] === :infectious
            hazards[i] += susceptibility[i] * shedding[j] * scale * period_multiplier[period]
          end
        end
      elseif states[i] === :infectious
        hazards[i] = recovery[period]
      end
    end
    score -= (right - left) * sum(hazards)
    for (time, i, next) in jumps
      if time == right
        score += log(hazards[i])
        states[i] = next
      end
    end
  end
  return score
end

function rate_forms()
  external(p, pop, i, states, period) = sparks[i] * period_multiplier[period]
  pair(p, pop, i, j, states, period) = susceptibility[i] * shedding[j] * p.scale * period_multiplier[period]
  matrix = [susceptibility[i] * shedding[j] for j in eachindex(shedding), i in eachindex(susceptibility)]
  precalculated(p, pop, i, j, states, period) = matrix[j, i] * p.scale * period_multiplier[period]
  source(p, pop, i, states, period) = shedding[i] * p.scale * period_multiplier[period]
  candidates = [[j for j in eachindex(shedding) if j != i && !iszero(shedding[j])]
                for i in eachindex(susceptibility)]
  function sparse_pair(p, pop, i, j, states, period)
    j in candidates[i] || error("Evaluated a pair outside the sparse candidate set")
    return pair(p, pop, i, j, states, period)
  end
  function total(p, pop, i, states, period)
    rate = external(p, pop, i, states, period)
    for j in eachindex(states)
      if j != i && states[j] === :infectious
        rate += pair(p, pop, i, j, states, period)
      end
    end
    return rate
  end
  return (full=SourceRates(external, pair),
          sparse=SourceRates(external, sparse_pair; candidates=candidates),
          dense=SourceRates(external, precalculated),
          factorized=SourceRates(external, FactorizedRates(collect(susceptibility), source)),
          total=total)
end

function recurrent_fixture()
  graph = DiseaseGraph([:susceptible, :infectious, :inactive],
                       [Transition(:acquire, :susceptible, :infectious; acquisition=true),
                        Transition(:clear, :infectious, :susceptible)]; infectious=[:infectious])
  initial = fill(:susceptible, 4)
  population = Population(DataFrame(person=["A", "B", "bystander", "D"]))
  jumps = [(0.5, 1, :infectious), (1.0, 2, :infectious), (1.25, 1, :susceptible),
           (2.0, 1, :infectious), (2.5, 2, :susceptible), (2.75, 1, :susceptible)]
  events = [Event(id, i, next === :infectious ? :acquire : :clear, time)
            for (id, (time, i, next)) in enumerate(jumps)]
  return graph, initial, population, jumps, events
end

@testset "History scores agree across rate representations" begin
  graph, initial, population, jumps, events = recurrent_fixture()
  history = History(graph, initial, followup, events)
  edited = retime(history, 1, 1.125)
  edited_jumps = copy(jumps)
  edited_jumps[1] = (1.125, 1, :infectious)
  # D supplies new positive pairs, while the infected bystander has zero shedding.
  augmented_jumps = [jumps; (0.25, 4, :infectious); (2.875, 4, :susceptible);
                     (0.375, 3, :infectious); (2.625, 3, :susceptible)]
  augmented = History(graph, initial, followup,
                      [events; Event(7, 4, :acquire, 0.25); Event(8, 4, :clear, 2.875);
                       Event(9, 3, :acquire, 0.375); Event(10, 3, :clear, 2.625)])
  no_events = History(graph, initial, followup)
  inactive = [:susceptible, :susceptible, :inactive, :susceptible]
  inactive_history = History(graph, inactive, followup, events)
  inactive_edited = retime(inactive_history, 1, 1.125)
  clear(p, pop, i, states, period) = recovery[period]

  @test [e.id for e in history.events] == collect(1:6)
  @test [e.id for e in edited.events] == [2, 1, 3, 4, 5, 6]
  @test history.events[1].time == 0.5

  for (name, acquire) in pairs(rate_forms())
    @testset "$name" begin
      rates = (acquire=acquire, clear=clear)
      model = EpidemicModel(ILM, graph, population, initial, followup, rates; changes=[change])
      inactive_model = EpidemicModel(ILM, graph, population, inactive, followup, rates; changes=[change])
      workspace = LikelihoodWorkspace(model)
      for (candidate, candidate_jumps, p) in ((history, jumps, (scale=1.0,)),
                                              (edited, edited_jumps, (scale=1.0,)),
                                              (edited, edited_jumps, (scale=1.75,)),
                                              (augmented, augmented_jumps, (scale=1.75,)),
                                              (no_events, Tuple{Float64,Int,Symbol}[], (scale=1.75,)),
                                              (history, jumps, (scale=1.0,)))
        reference = independent_sis_score(initial, candidate_jumps, p.scale)
        fresh = replay(model, candidate, p)
        reused = replay(model, candidate, p; workspace=workspace)
        @test fresh.epidemic ≈ reference
        @test sum(reused) ≈ reference
        @test reused.source == 0.0
      end

      p = (scale=1.0,)
      @test sum(replay(model, no_events, p; workspace=workspace)) ≈ -sum(sparks) * 4.5
      # The bystander never jumps. Its only contribution is integrated acquisition pressure.
      @test sum(replay(model, history, p; workspace=workspace)) -
            sum(replay(inactive_model, inactive_history, p)) ≈ -5.4375
      @test sum(replay(model, edited, p; workspace=workspace)) -
            sum(replay(inactive_model, inactive_edited, p)) ≈ -5.125
    end
  end
end

function log_sum_exp(values)
  largest = maximum(values)
  return largest + log(sum(exp(value - largest) for value in values))
end

@testset "Recurrent source assignments marginalize to the epidemic score" begin
  graph, initial, population, jumps, events = recurrent_fixture()
  history = History(graph, initial, followup, events)
  edited = retime(history, 1, 1.125)
  a1, b1, a2 = EpisodeID(1, 1), EpisodeID(2, 2), EpisodeID(1, 4)
  clear(p, pop, i, states, period) = recovery[period]
  p = (scale=1.0,)
  for acquire in (rate_forms().full, rate_forms().sparse, rate_forms().dense, rate_forms().factorized)
    rates = (acquire=acquire, clear=clear)
    marginal = EpidemicModel(ILM, graph, population, initial, followup, rates; changes=[change])
    joint = EpidemicModel(TNILM, graph, population, initial, followup, rates; changes=[change])

    probabilities = source_probabilities(marginal, history, p)
    @test probabilities[a1] == Dict(nothing => 1.0)
    @test probabilities[b1][a1] ≈ 1.0 / 1.5
    @test probabilities[a2][b1] ≈ 12.0 / 12.5
    @test all(probs -> sum(values(probs)) ≈ 1.0, values(probabilities))
    edited_probabilities = source_probabilities(marginal, edited, p)
    @test edited_probabilities[b1] == Dict(nothing => 1.0)
    @test edited_probabilities[a1][b1] ≈ 6.0 / 6.25

    scores = Float64[]
    for bsource in (nothing, a1), asource in (nothing, b1)
      links = [Transmission(a1, nothing), Transmission(b1, bsource), Transmission(a2, asource)]
      score = replay(joint, history, p; sources=links)
      @test score.epidemic ≈ independent_sis_score(initial, jumps, p.scale)
      @test score.source ≈ log(probabilities[b1][bsource]) + log(probabilities[a2][asource])
      push!(scores, sum(score))
    end
    @test log_sum_exp(scores) ≈ sum(replay(marginal, history, p))
    original_links = [Transmission(a1, nothing), Transmission(b1, a1), Transmission(a2, b1)]
    workspace = LikelihoodWorkspace(joint)
    original_score = replay(joint, history, p; sources=original_links, workspace=workspace)
    @test exp(original_score.source) ≈ 0.64
    rejected_score = replay(joint, edited, p; sources=original_links, workspace=workspace)
    @test isfinite(rejected_score.epidemic)
    @test rejected_score.source == -Inf
    @test sum(replay(joint, history, p; sources=original_links, workspace=workspace)) ≈ sum(original_score)
    recovered_links = sample_sources(MersenneTwister(631), marginal, edited, p)
    @test isfinite(sum(replay(joint, edited, p; sources=recovered_links)))
  end

  total_rates = (acquire=rate_forms().total, clear=clear)
  total_model = EpidemicModel(ILM, graph, population, initial, followup, total_rates; changes=[change])
  @test_throws ArgumentError source_probabilities(total_model, history, p)
end

@testset "Joint source and order probabilities" begin
  graph = DiseaseGraph([:susceptible, :infectious],
                       [Transition(:acquire, :susceptible, :infectious; acquisition=true)]; infectious=[:infectious])
  initial = [:susceptible, :susceptible, :infectious]
  population = Population(DataFrame(person=["A", "B", "C"]))
  weights = [0.0 99.0 0.0; 99.0 0.0 0.0; 1.0 1.0 0.0]
  rates = (acquire=SourceRates(0.0, weights),)
  marginal = EpidemicModel(ILM, graph, population, initial, followup, rates)
  joint = EpidemicModel(TNILM, graph, population, initial, followup, rates)
  c = EpisodeID(3, 0)
  marginal_scores = Float64[]
  joint_scores = Float64[]
  for (first, second) in ((1, 2), (2, 1))
    history = History(graph, initial, followup,
                      [Event(1, first, :acquire, 1.0), Event(2, second, :acquire, 2.0)])
    first_episode, second_episode = EpisodeID(first, 1), EpisodeID(second, 2)
    push!(marginal_scores, sum(replay(marginal, history)))
    for source in (first_episode, c)
      links = [Transmission(first_episode, c), Transmission(second_episode, source)]
      push!(joint_scores, sum(replay(joint, history; sources=links)))
    end
    probabilities = source_probabilities(marginal, history)
    @test probabilities[first_episode] == Dict(c => 1.0)
    @test probabilities[second_episode][first_episode] ≈ 0.99
    @test probabilities[second_episode][c] ≈ 0.01
  end
  @test marginal_scores ≈ fill(log(100.0) - 102.0, 2)
  @test log_sum_exp(joint_scores) ≈ log_sum_exp(marginal_scores)
  @test exp.(marginal_scores .- log_sum_exp(marginal_scores)) ≈ [0.5, 0.5]
  @test exp.(joint_scores .- log_sum_exp(joint_scores)) ≈ [0.495, 0.005, 0.495, 0.005]

  history = History(graph, initial, followup,
                    [Event(1, 1, :acquire, 1.0), Event(2, 2, :acquire, 2.0)])
  a, b = EpisodeID(1, 1), EpisodeID(2, 2)
  prior_weights = ones(3, 3)
  prior_weights[3, 2] = 0.0
  prior = TransmissionNetworkPrior(zeros(3), prior_weights)
  constrained = EpidemicModel(TNILM, graph, population, initial, followup, rates; tnprior=prior)
  direct = replay(constrained, history; sources=[Transmission(a, c), Transmission(b, a)])
  state = EpidemicState(history)
  @test logtarget(MCMC(joint), state; integrate_sources=:all, max_assignments=1) ≈ marginal_scores[1]
  @test_throws ArgumentError logtarget(MCMC(marginal), state; integrate_sources=:all)
  fixed = EpidemicState(history; transmissions=[Transmission(a,c)])
  @test logtarget(MCMC(constrained), fixed; integrate_sources=[b]) ≈ marginal_scores[1]
  @test logtarget(MCMC(constrained), state; integrate_sources=[b]) == -Inf
  @test sum(direct) ≈ marginal_scores[1]
  @test direct.source == 0.0
  @test replay(constrained, history; sources=[Transmission(a, c), Transmission(b, c)]).source == -Inf
end

@testset "Factorized acquisition excludes an infectious recipient as a source" begin
  graph = DiseaseGraph([:colonized, :coinfected],
                       [Transition(:acquire, :colonized, :coinfected; acquisition=true)]; infectious=[:colonized])
  initial = [:colonized, :colonized]
  population = Population(DataFrame(person=["A", "B"]))
  history = History(graph, initial, followup, [Event(1, 1, :acquire, 0.5)])
  # Subtracting a dominating self contribution from the pooled rate would
  # discard the true hazard of 1.0 for A.
  rates = (acquire=SourceRates(0.0, FactorizedRates([1.0, 0.0], [1e20, 1.0])),)
  model = EpidemicModel(ILM, graph, population, initial, followup, rates)
  @test sum(replay(model, history)) ≈ -0.5
  @test source_probabilities(model, history)[EpisodeID(1, 1)] == Dict(EpisodeID(2, 0) => 1.0)
end

@testset "Factorized source sum overflow preserves finite pair rates" begin
  graph = DiseaseGraph([:susceptible, :infectious],
                       [Transition(:acquire, :susceptible, :infectious; acquisition=true)]; infectious=[:infectious])
  initial = [:susceptible, :infectious, :infectious]
  population = Population(DataFrame(person=["A", "B", "C"]))
  history = History(graph, initial, followup, [Event(1, 1, :acquire, 1.0)])
  recipient, source = 1e-308, 1e308
  rates = (acquire=SourceRates(0.0, FactorizedRates(recipient, source)),)
  model = EpidemicModel(ILM, graph, population, initial, followup, rates)
  total = 2 * (recipient * source)
  @test sum(replay(model, history)) ≈ log(total) - total
  @test source_probabilities(model, history)[EpisodeID(1, 1)] == Dict(EpisodeID(2, 0) => 0.5, EpisodeID(3, 0) => 0.5)
end

@testset "Pooled pressure and external pressure together can round to infinity" begin
  top = floatmax(Float64)
  unit = top - prevfloat(top)
  # The source weights add to 1.0 in roster order. Each small pair rate
  # is just under 5/8 of a unit, leaving room for the external pressure.
  weights = [0.0, 1 - 4 * 2.0^-53, fill(5 * 2.0^-56, 4)...]
  pop = Population(DataFrame(id=1:6))
  initial = [:S, :I, :I, :I, :I, :I]
  rates = (infection=SourceRates(unit, FactorizedRates(top, weights)),)
  m = EpidemicModel(ILM, SI, pop, initial, (0, 1e-308), rates)
  h = History(m.graph, m.initial, m.window, [Event(1, 1, :infection, 5e-309)])
  work = LikelihoodWorkspace(m)
  @test Pathogen._rates!(work, m, NamedTuple(), 1) == prevfloat(top)
  score = replay(m, h)
  @test isfinite(score.epidemic)
  @test replay(m, h; incremental=true) ≈ score

  # Parameterizing a single factor leaves the same individual products.
  scaled = (infection=SourceRates(unit, FactorizedRates(RateFormula(:scale), weights)),)
  fitted = EpidemicModel(ILM, SI, pop, initial, m.window, scaled)
  p = (scale=top,)
  @test Pathogen._rates!(LikelihoodWorkspace(fitted), fitted, p, 1) == prevfloat(top)
  @test replay(fitted, h, p) ≈ score
  @test replay(fitted, h, p; incremental=true) ≈ score

  # A genuinely unrepresentable total must still fail.
  excessive = (infection=SourceRates(3unit, FactorizedRates(top, weights)),)
  @test_throws DomainError replay(EpidemicModel(ILM, SI, pop, initial, m.window, excessive), h)
end

@testset "Every positive factorized rate must be representable" begin
  graph = DiseaseGraph(SI)
  initial = [:S, :I, :I, :I, :I]
  population = Population(DataFrame(person=1:5))
  history = History(graph, initial, followup, [Event(1, 1, :infection, 1.0)])
  rates = (infection=SourceRates(0.0, FactorizedRates(1e-124, 1e-200)),)
  model = EpidemicModel(ILM, graph, population, initial, followup, rates)
  @test_throws DomainError replay(model, history)
  @test_throws DomainError source_probabilities(model, history)

  # Both the outside contribution and the large source could support
  # the jump. Neither permits dropping another positive source.
  contact = FactorizedRates(1.e-200,[0.,1.e200,0.,1.e-200,0.])
  mixed = (infection=SourceRates(0.1,contact),)
  m = EpidemicModel(ILM,graph,population,initial,followup,mixed)
  @test_throws DomainError replay(m,history)
  @test_throws DomainError replay(m,history;incremental=true)
  @test_throws DomainError source_probabilities(m,history)
end

struct TotalRate
  values::Vector{Float64}
end
(rate::TotalRate)(p, pop, i, states, period) = rate.values[i]

@testset "Optional scratch for multiple infectious states" begin
  graph = DiseaseGraph([:carrier, :active, :neutral],
                       [Transition(:acquire, :carrier, :neutral; acquisition=true)];
                       infectious=[:carrier, :active])
  population = Population(DataFrame(person=["A", "B", "C"]))
  initial = [:carrier, :active, :carrier]
  window = (0.0, 2.0)
  history = History(graph, initial, window, [Event(1, 1, :acquire, 0.5)])
  weights = [1e20 0.0 0.0; 1.0 0.0 0.0; 0.25 0.0 1e20]
  pair = EpidemicModel(ILM, graph, population, initial, window,
                       (acquire=SourceRates(0.0, weights),))
  total = EpidemicModel(ILM, graph, population, initial, window,
                        (acquire=TotalRate([1.25, 0.0, 0.0]),))
  pair_work, total_work = LikelihoodWorkspace(pair), LikelihoodWorkspace(total)
  @test pair_work.infectious isa Vector{Int}
  @test total_work.infectious === nothing
  expected = log(1.25) - 0.5 * 1.25
  for model in (pair, total), work in (pair_work, total_work)
    @test sum(replay(model, history; workspace=work)) ≈ expected
    @test sum(replay(model, History(graph, initial, window); workspace=work)) ≈ -2.5
  end
end

end
