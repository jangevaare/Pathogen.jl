include("interaction_oracle.jl")

function history_fixture(M=ILM)
  population = Population(DataFrame(id=[1, 2]))
  rates = (acquire=SourceRates(0.5, [0.0 1.0; 1.0 0.0]), recover=0.5)
  T, u = log(4.0), 0.6762752085397787
  model = EpidemicModel(M, DiseaseGraph(:SIS), population, [:S, :S], (0, T), rates)
  known = History(model.graph, model.initial, model.window, [Event(1, 2, :acquire, u)])
  law = VisitSchedule([(1, T/3), (1, 2T/3), (1, T), (2, T/3), (2, T)];
                      missed=[false, true, false, false, false], sensitivity=0.8, specificity=0.9)
  data = [false, missing, false, false, true]
  return MCMC(model, law, data; fixed_paths=Dict(2=>known.events)), known
end

@testset "No source decomposition or dense workspace required" begin
  T = log(4.0)
  g = DiseaseGraph(:SIS)
  function total_only(n)
    return EpidemicModel(ILM, g, Population(DataFrame(id=1:n)), fill(:S, n),
                          (0, T), (acquire=0.5, recover=0.5))
  end
  m = total_only(1)
  rng = MersenneTwister(9341)
  sim = simulate!(rng, Simulation(m))
  law = VisitSchedule([(1, T)]; sensitivity=0.8, specificity=0.9)
  worker = Pathogen._model_only(MCMC(observe(rng, sim, law)))
  @test worker.model isa EpidemicModel{ILM}
  @test worker.model.population === m.population && worker.model.rates === m.rates
  @test worker.model.observations === law
  @test m.observations === nothing
  @test m.population.distances === nothing
  @test_throws ArgumentError sample_sources(rng, m, sim.history)
  @test_throws ArgumentError replay(m, sim.history; sources=Transmission[])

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
  @test_throws ArgumentError iterate!(fit, 1; moves=(WithSources(ShiftEventTime(1.0)),))
  @test_throws ArgumentError iterate!(fit, 1; moves=(ResampleSources(),))
  @test_throws ArgumentError summary(fit; burnin=30)
  @test_throws ArgumentError summary(fit; thin=0)
  @test history_draws(fit, 1; burnin=2, thin=3).sweep == collect(2:3:29)

  # With positive pressure but no acquisitions, even a network of zeros
  # would introduce a quadratic term. Check the live fit and warmed scratch.
  function footprint(n)
    model = total_only(n)
    work = LikelihoodWorkspace(model)
    h = History(g, model.initial, model.window)
    @test sum(replay(model, h; workspace=work)) ≈ -0.5 * n * T
    f = MCMC(model; fixed_paths=Dict(i=>Event[] for i in 2:n))
    start!(MersenneTwister(14), f; history=h)
    iterate!(f, 1)
    @test !any(k -> getfield(work, k) isa AbstractMatrix, fieldnames(typeof(work)))
    return Base.summarysize((work, f))
  end
  @test footprint(1024) < 7 * footprint(256)

  # Exercise both sides of the support. Exact masses are checked in history_observations.
  for missed in (false, true)
    schedule = VisitSchedule([(1, T)]; sensitivity=0.8, specificity=0.9, missed=[missed])
    f = MCMC(m, schedule, missed ? [missing] : [false])
    start!(rng, f; history=empty)
    iterate!(f, 96)
    rows = history_draws(f, 1; burnin=1)
    @test any(rows.acquired) && any(.!rows.acquired)
    @test any(rows.acquired .& .!rows.infectious)
    @test mean(skipmissing(rows.first_time)) ≈ summary(f; burnin=1).mean_first_time[1]
  end
end

@testset "An uncertain path changes a known person's hazard" begin
  rng = MersenneTwister(1555)
  fit, known = history_fixture()
  @test_throws ArgumentError start!(rng, fit; initializer=:simulation)
  start!(rng, fit; history=known)
  h = History(known.graph, known.initial, known.window, [Event(2, 1, :acquire, 0.2); known.events])
  work = LikelihoodWorkspace(fit.problem.model)
  function others(path)
    m = fit.problem.model
    return sum(replay(m, path)) - Pathogen._path_logdensity!(work, m, path, NamedTuple(), 1)
  end
  u = first(known).time
  @test others(h) - others(known) ≈ log(3) - (u - 0.2)
  expected = interaction_oracle(u, 0.8)
  @test expected.acquired ≈ 0.5230703689981233
  @test expected.infectious ≈ 0.2796013244347452
  @test expected.to_other ≈ 0.1355384784237799
  @test expected.events ≈ 0.8654958027594117
  @test expected.first_time ≈ 0.7318346725422114
  @test interaction_oracle(u, 0.95).acquired < expected.acquired
  iterate!(fit, 96)
  rows = history_draws(fit, 1; burnin=1)
  times = coalesce.(rows.first_time, known.window[2])
  @test all(d -> collect(events_for(d.history, 2)) == known.events, first(fit.markov_chains).draws)
  @test all(d -> sum(replay(fit, d)) ≈ sum(d.score), first(fit.markov_chains).draws[1:12:end])
  @test summary(fit).hidden == [true, false]
  @test summary(fit; time=0).p_acquired == [0.0, 0.0]
  @test all(ismissing, summary(fit; time=0).mean_first_time)
  attribution = source_probabilities(fit, 1; burnin=1)
  @test attribution.occurrence == mean(rows.acquired)
  @test sum(values(attribution.probabilities)) ≈ 1.0
  @test 0 < attribution.probabilities[(2, 1)] < 1
  @test attribution.probabilities[(2, 1)] ≈ (2/3) * mean(times[rows.acquired] .> u)
  # For the known acquisition, average across all possible parent episodes.
  to_other = [(2/3) * (state_at(d.history, 1, u; side=:left) == :I)
              for d in first(fit.markov_chains).draws[2:end]]
  sources = source_probabilities(fit, 2; burnin=1)
  @test sources.occurrence == 1
  @test 1 - sources.probabilities[nothing] ≈ mean(to_other)
  # Checked separately by integrating over the first infection time and
  # the sum of the recovery and reacquisition waits after u.
  @test expected.return_chain ≈ 0.008517150828926313
  @test source_probabilities(fit, 2; episode=2).probabilities === missing
  @test_throws ArgumentError source_probabilities(fit, 2; episode=0)
  fixed = MCMC(fit.problem.model, fit.problem.law, fit.problem.data; fixed_paths=known)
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
  jumps = [Event(50, 1, :acquire, 0.1), Event(9, 2, :acquire, 0.2),
           Event(27, 1, :recover, 0.3), Event(40, 2, :recover, 0.4),
           Event(8, 2, :acquire, 0.5), Event(3, 1, :acquire, 0.6),
           Event(17, 3, :recover, 0.7)]
  paths = [History(graph, start, (0, 1), jumps[ids])
           for ids in (1:7, [1, 2, 3, 6, 7], 1:3)]
  for family in (TNILM, ILM)
    prior = family == TNILM ? TransmissionNetworkPrior(ones(3), fill(0.5, 3, 3)) : nothing
    model = EpidemicModel(family, graph, pop, start, (0, 1), rates;
                          changes=[0.55], tnprior=prior)
    fit = MCMC(model)
    rng = MersenneTwister(188)
    for h in paths
      start!(rng, fit; history=h)
    end
    full = [source_probabilities(model, h)[EpisodeID(1, 3)] for h in paths[1:2]]
    empty!(calls)
    result = source_probabilities(fit, 1; episode=2, burnin=0)
    @test calls == [1, 1]
    @test result.occurrence == 2/3
    @test result.probabilities[(2, 2)] ≈ full[1][EpisodeID(2, 8)] / 2
    @test result.probabilities[(2, 1)] ≈ full[2][EpisodeID(2, 9)] / 2
    @test result.probabilities[(3, 0)] ≈ mean(w[EpisodeID(3, 0)] for w in full)
    @test result.probabilities[nothing] ≈ mean(w[nothing] for w in full)
    @test sum(values(result.probabilities)) ≈ 1.0
    empty!(calls)
    @test source_probabilities(fit, 1; episode=3, burnin=0).probabilities === missing
    @test isempty(calls)
    @test_throws BoundsError source_probabilities(fit, 4; burnin=0)

    # Compare the log sums on three draws with the roster calculation on
    # nine draws. The ILM can now use compensated sums of ordinary rates.
    small = transmission_probabilities(fit; episode=2, estimator=:conditional, burnin=0)
    for _ in 1:2, h in paths
      start!(rng,fit;history=h)
    end

    # The full table combines both possible episodes of person 2. Grouped
    # questions and the table must also reset eligibility after a gap.
    for method in (family == TNILM ? (:draw,:conditional) : (:conditional,))
      pairs = transmission_probabilities(fit; episode=2, estimator=method, burnin=0)
      if method === :conditional
        @test pairs.occurrence == small.occurrence
        @test pairs.joint_probability ≈ small.joint_probability
        @test pairs.probability[1:8] ≈ small.probability[1:8]
      end
      @test pairs.recipient == repeat(1:3; inner=4)
      @test pairs.source == repeat(0:3; outer=3)
      @test all(ismissing, pairs.probability[9:12])
      @test all(==(-Inf), pairs.log_joint_probability[9:12])
      q = [InfectedBy(1,j; episode=2, estimator=method) for j in (0,2,3)]
      batch = posterior(fit, q; burnin=0)
      for (j,answer) in zip((0,2,3),batch)
        @test ismissing(last(answer.draws.value))
        @test pairs.probability[j+1] ≈ summary(answer).estimate
        @test pairs.joint_probability[j+1] ≈ summary(answer).joint_probability
      end
      by_episode = source_probabilities(fit, 1; episode=2, estimator=method, burnin=0)
      @test pairs.probability[3] ≈ sum(get(by_episode.probabilities,(2,k),0.) for k in 1:2)
    end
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
  # With 38 equally weighted histories, each tail of a 95% interval
  # contains less than one whole draw. Its limits are the observed extremes.
  @test length(retained) == 38
  band = epidemic_trajectory(fit; state=:I, times, burnin=5, thin=3, level=0.95).table
  counts(t) = [state_counts(h, t)[:I] for h in retained]
  @test band.time == times
  @test band.mean ≈ [mean(counts(t)) for t in times]
  @test band.lower == [minimum(counts(t)) for t in times]
  @test band.upper == [maximum(counts(t)) for t in times]
end

@testset "Averaging conditional source tables preserves rare origins" begin
  # One very small outside rate competes with two sources of very
  # different strengths. A third of the histories have no acquisition.
  pop = Population(DataFrame(id=1:3))
  rates = zeros(3,3)
  rates[1,2], rates[3,2] = 1.e100, 1.e-210
  m = ILM(pop,SI(SourceRates(1.e-300,rates)); initial=[:I,:S,:I],window=(0.,1.e-100))
  fit = MCMC(m)
  events = History(m,[Event(2,:S=>:I,5.e-101)])
  rng = MersenneTwister(33)
  for k in 1:12
    start!(rng,fit;history=iszero(k % 3) ? History(m) : events)
  end
  bycase = source_probabilities(fit,2;burnin=0)
  rows = transmission_probabilities(fit;burnin=0)
  @test all(ismissing,rows.probability[rows.recipient .!= 2])
  child = rows[rows.recipient .== 2,:]
  @test child.source == 0:3
  @test all(==(2/3),child.occurrence)
  @test child.probability[1] == 0.0
  @test child.log_joint_probability[1] ≈ log(2/3) + log(1.e-300) - log(1.e100)
  @test child.log_joint_probability[1] ≈ bycase.log_joint_probabilities[nothing]
  @test child.log_joint_probability[4] ≈ bycase.log_joint_probabilities[(3,0)]
  @test child.probability[4] ≈ 1.e-310
  @test child.log_joint_probability[3] == -Inf
  @test sum(child.probability) ≈ 1.
  @test sum(child.joint_probability) ≈ 2/3
end

@testset "An infectious roster follows recoveries and repeat acquisitions" begin
  rng = StableRNG(8058)
  for n in (63,64,70)
    pop = Population(DataFrame(id=1:n))
    initial = [i in (1,n) ? :I : :S for i in 1:n]
    events = [Event(2,:acquire,1.),Event(1,:recover,2.),Event(n,:recover,3.),
              Event(1,:acquire,4.),Event(n-1,:acquire,4.),Event(2,:recover,6.),
              Event(2,:acquire,7.)]
    pair = rand(rng,n,n)
    masked = sparse(pair .* (pair .> 0.4))
    prior = TransmissionNetworkPrior(fill(1.e-220,n),fill(3.e-220,n,n))
    prior.internal[1,2] = 0.
    for risk in (SourceRates(1.,pair),SourceRates(1.,masked),
                 SourceRates(1.,pair;candidates=[[n,1,2] for _ in 1:n]))
      rates = (acquire=risk,recover=.5)
      m = EpidemicModel(TNILM,DiseaseGraph(:SIS),pop,initial,(0.,8.),rates;tnprior=prior)
      h = History(m,events;ties=:course)
      shorter = History(m,events[1:4])
      # Check the left state at a tied jump and reuse the same
      # buffer across histories with different final infectious sets.
      buffer = Pathogen._source_buffer(n)
      function rows(history,scratch,weights)
        terms = []
        ok = Pathogen._each_source(m,history,(;);buffer=scratch,weights) do child,options
          push!(terms,child=>copy(options))
          true
        end
        @test ok
        return terms
      end
      for history in (h,shorter,h), weights in (Pathogen._source_rates,Pathogen._source_logs)
        @test rows(history,buffer,weights) == rows(history,nothing,weights)
      end
      a = StableRNG(4488)
      expected = [Transmission(child,first(Pathogen._draw_origin(a,logs)))
                  for (child,logs) in rows(h,nothing,Pathogen._source_logs)]
      b = StableRNG(4488)
      @test sample_sources(b,m,h) == expected
      @test rand(a) == rand(b)
    end
  end
end
