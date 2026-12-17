using Statistics: std
include("interaction_oracle.jl")

function history_fixture(M=ContinuousTimeILM)
  population = Population(DataFrame(id=[1, 2]))
  rates = (acquire=SourceRates(0.5, [0.0 1.0; 1.0 0.0]), recover=0.5)
  T, u = log(4.0), 0.6762752085397787
  model = EpidemicModel(M, DiseaseGraph(:SIS), population, [:S, :S], (0, T), rates)
  known = History(model.graph, model.initial, model.window, [Occurrence(1, 2, :acquire, u)])
  law = VisitSchedule([(1, T/3), (1, 2T/3), (1, T), (2, T/3), (2, T)];
                      missed=[false, true, false, false, false], sensitivity=0.8, specificity=0.9)
  data = [false, missing, false, false, true]
  return MCMC(model, law, data; hidden=[1]), known
end

function history_batch_error(x)
  # Use nonoverlapping batch means so autocorrelation affects the tolerance.
  batches = vec(mean(reshape(x, 100, :); dims=1))
  return std(batches) / sqrt(length(batches))
end

@testset "No source decomposition or dense workspace required" begin
  T = log(4.0)
  g = DiseaseGraph(:SIS)
  function total_only(n)
    return EpidemicModel(ContinuousTimeILM, g, Population(DataFrame(id=1:n)), fill(:S, n),
                          (0, T), (acquire=0.5, recover=0.5))
  end
  m = total_only(1)
  rng = MersenneTwister(9341)
  sim = simulate!(rng, Simulation(m))
  law = VisitSchedule([(1, T)]; sensitivity=0.8, specificity=0.9)
  @test Pathogen._model_only(MCMC(observe(rng, sim, law))).model === m
  @test m.population.distances === nothing
  @test_throws ArgumentError sample_sources(rng, m, sim.history)
  @test_throws ArgumentError replay(m, sim.history; sources=EpisodeLink[])

  fit = MCMC(m, law, [false])
  empty = History(g, [:S], (0, T))
  start!(rng, fit; history=empty)
  reference = deepcopy(fit)
  stream = copy(rng)
  iterate!(rng, fit, 10)
  saved = deepcopy(fit.markov_chains[1].draws[1:11])
  iterate!(rng, fit, 19)
  iterate!(stream, reference, 29)
  chain = first(fit.markov_chains)
  @test length(chain) == 29
  @test all(d -> d.sources === nothing, chain.draws)
  @test all(d -> d.score.source == 0 && sum(d.score) ≈ sum(replay(fit, d)), chain.draws)
  @test [d.history.events for d in chain.draws] ==
        [d.history.events for d in first(reference.markov_chains).draws]
  @test [d.history.events for d in chain.draws[1:11]] == [d.history.events for d in saved]
  @test rand(rng) == rand(stream)
  @test_throws ArgumentError source_probabilities(fit, 1)
  @test_throws ArgumentError iterate!(fit, 1; moves=(WithSources(ShiftTime(1.0)),))
  @test_throws ArgumentError iterate!(fit, 1; moves=(RefreshSources(),))
  @test_throws ArgumentError summary(fit; burnin=30)
  @test_throws ArgumentError summary(fit; thin=0)
  @test history_draws(fit, 1; burnin=2, thin=3).sweep == collect(2:3:29)

  # With positive pressure but no acquisitions, even a network of zeros
  # would introduce a quadratic term. Check the live fit and warmed scratch.
  function footprint(n)
    model = total_only(n)
    work = HistoryWorkspace(model)
    h = History(g, model.initial, model.window)
    @test sum(replay(model, h; workspace=work)) ≈ -0.5 * n * T
    f = MCMC(model; hidden=[1])
    start!(MersenneTwister(14), f; history=h)
    iterate!(f, 1)
    @test !any(k -> getfield(work, k) isa AbstractMatrix, fieldnames(typeof(work)))
    return Base.summarysize((work, f))
  end
  @test footprint(1024) < 7 * footprint(256)

  # A stochastic check distinct from the deterministic observation identities.
  for missed in (false, true)
    schedule = VisitSchedule([(1, T)]; sensitivity=0.8, specificity=0.9, missed=[missed])
    f = MCMC(m, schedule, missed ? [missing] : [false])
    start!(rng, f; history=empty)
    iterate!(f, 5100)
    rows = history_draws(f, 1; burnin=101)
    @test any(rows.acquired) && any(.!rows.acquired)
    @test any(rows.acquired .& .!rows.infectious)
    @test abs(mean(rows.infectious) - (missed ? 3/8 : 2/17)) < 6 * history_batch_error(rows.infectious)
    @test abs(mean(rows.acquired) - (missed ? 1/2 : 5/17)) < 6 * history_batch_error(rows.acquired)
    @test mean(skipmissing(rows.first_time)) ≈ summary(f; burnin=101).mean_first_time[1]
  end
end

@testset "An uncertain path changes a known person's hazard" begin
  rng = MersenneTwister(1555)
  fit, known = history_fixture()
  @test_throws ArgumentError start!(rng, fit)
  start!(rng, fit; history=known)
  h = History(known.graph, known.initial, known.window, [Occurrence(2, 1, :acquire, 0.2); known.events])
  work = HistoryWorkspace(fit.problem.model)
  function others(path)
    m = fit.problem.model
    return sum(replay(m, path)) - Pathogen._path_logdensity!(work, m, path, NamedTuple(), 1)
  end
  u = first(known).time
  @test others(h) - others(known) ≈ log(3) - (u - 0.2)
  expected = interaction_oracle(u, 0.8)
  iterate!(fit, 6100)
  rows = history_draws(fit, 1; burnin=101)
  @test abs(mean(rows.acquired) - expected.acquired) < 6 * history_batch_error(rows.acquired)
  @test abs(mean(rows.infectious) - expected.infectious) < 6 * history_batch_error(rows.infectious)
  @test abs(mean(rows.events) - expected.events) < 6 * history_batch_error(rows.events)
  times = coalesce.(rows.first_time, known.window[2])
  @test abs(mean(times) - expected.censored) < 6 * history_batch_error(times)
  residuals = (times .- expected.first_time) .* rows.acquired
  @test abs(mean(residuals)) < 6 * history_batch_error(residuals)
  @test all(d -> collect(events_for(d.history, 2)) == known.events, first(fit.markov_chains).draws)
  @test all(d -> sum(replay(fit, d)) ≈ sum(d.score), first(fit.markov_chains).draws[1:100:end])
  @test summary(fit).hidden == [true, false]
  @test summary(fit; time=0).p_acquired == [0.0, 0.0]
  @test all(ismissing, summary(fit; time=0).mean_first_time)
  attribution = source_probabilities(fit, 1; burnin=101)
  @test attribution.occurrence == mean(rows.acquired)
  @test sum(values(attribution.probabilities)) ≈ 1.0
  @test 0 < attribution.probabilities[(2, 1)] < 1
  source_errors = rows.acquired .* ((2/3) .* (times .> u) .- expected.from_other)
  @test abs(mean(source_errors)) < 6 * history_batch_error(source_errors)
  @test attribution.probabilities[(2, 1)] ≈ (2/3) * mean(times[rows.acquired] .> u)
  # For the known acquisition, average across all possible parent episodes.
  to_other = [(2/3) * (state_at(d.history, 1, u; side=:left) == :I)
              for d in first(fit.markov_chains).draws[102:end]]
  sources = source_probabilities(fit, 2; burnin=101)
  @test sources.occurrence == 1
  @test 1 - sources.probabilities[nothing] ≈ mean(to_other)
  @test abs(mean(to_other) - expected.to_other) < 6 * history_batch_error(to_other)
  # Checked separately by integrating over the first infection time and
  # the sum of the recovery and reacquisition waits after u.
  @test expected.return_chain ≈ 0.008517150828926313
  @test source_probabilities(fit, 2; episode=2).probabilities === missing
  @test_throws ArgumentError source_probabilities(fit, 2; episode=0)
  fixed = MCMC(fit.problem.model, fit.problem.law, fit.problem.data; hidden=Int[])
  start!(rng, fixed; history=known)
  iterate!(fixed, 10)
  @test summary(fixed).p_acquired == [0, 1]
  @test all(!x for x in summary(fixed).hidden)
end

@testset "Attribution asks only about the requested episode" begin
  graph = DiseaseGraph(:SIS)
  start = [:S, :S, :I]
  pop = Population(DataFrame(id=1:3))
  calls = Int[]
  function external(p, pop, i, states, period)
    push!(calls, i) # Record which recipients were queried.
    return 0.5
  end
  pair(p, pop, i, j, states, period) = j * period / 4
  rates = (acquire=SourceRates(external, pair), recover=1.0)
  jumps = [Occurrence(50, 1, :acquire, 0.1), Occurrence(9, 2, :acquire, 0.2),
           Occurrence(27, 1, :recover, 0.3), Occurrence(40, 2, :recover, 0.4),
           Occurrence(8, 2, :acquire, 0.5), Occurrence(3, 1, :acquire, 0.6),
           Occurrence(17, 3, :recover, 0.7)]
  paths = [History(graph, start, (0, 1), jumps[ids])
           for ids in (1:7, [1, 2, 3, 6, 7], 1:3)]
  for family in (TNILM, ContinuousTimeILM)
    prior = family == TNILM ? TNPrior(ones(3), fill(0.5, 3, 3)) : nothing
    model = EpidemicModel(family, graph, pop, start, (0, 1), rates;
                          changes=[0.55], tnprior=prior)
    fit = MCMC(model)
    rng = MersenneTwister(188)
    for h in paths
      start!(rng, fit; history=h)
    end
    full = [source_probabilities(model, h)[Episode(1, 3)] for h in paths[1:2]]
    empty!(calls)
    result = source_probabilities(fit, 1; episode=2, burnin=0)
    @test calls == [1, 1]
    @test result.occurrence == 2/3
    @test result.probabilities[(2, 2)] ≈ full[1][Episode(2, 8)] / 2
    @test result.probabilities[(2, 1)] ≈ full[2][Episode(2, 9)] / 2
    @test result.probabilities[(3, 0)] ≈ mean(w[Episode(3, 0)] for w in full)
    @test result.probabilities[nothing] ≈ mean(w[nothing] for w in full)
    @test sum(values(result.probabilities)) ≈ 1.0
    empty!(calls)
    @test source_probabilities(fit, 1; episode=3, burnin=0).probabilities === missing
    @test isempty(calls)
    @test_throws BoundsError source_probabilities(fit, 4; burnin=0)
  end
end

@testset "Summaries and posterior counts agree with individual draws" begin
  fit, known = history_fixture()
  start!(MersenneTwister(268), fit, 2; history=known)
  iterate!(fit, 60)
  times = [0.0, first(known).time, known.window[2]]
  retained = [d.history for chain in fit.markov_chains for d in chain.draws[6:3:end]]
  for time in times
    table = summary(fit; time=time, thin=3, burnin=5)
    for i in 1:2
      rows = history_draws(fit, i; time=time, thin=3, burnin=5)
      @test table.p_acquired[i] == mean(rows.acquired)
      @test table.p_infectious[i] == mean(rows.infectious)
      @test table.mean_events[i] == mean(rows.events)
      @test table.mean_episodes[i] == mean(rows.episodes)
      if any(rows.acquired)
        @test table.mean_first_time[i] ≈ mean(skipmissing(rows.first_time))
      else
        @test ismissing(table.mean_first_time[i])
      end
    end
  end
  @test_throws ArgumentError summary(fit; time=-0.1)
  @test_throws ArgumentError summary(fit; burnin=61)
  band = Pathogen._epidemic_curve_distribution(retained, :I, times; credibleinterval=1.0)
  counts(t) = [state_counts(h, t)[:I] for h in retained]
  @test band[1:3] == [(t, minimum(counts(t))) for t in times]
  @test band[4:end] == [(t, maximum(counts(t))) for t in reverse(times)]
end
