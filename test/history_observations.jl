using Test, Random, Pathogen

@testset "Scheduled visits and exact SIS observations" begin
  rng = MersenneTwister(471)
  graph = DiseaseGraph([:S, :I], [Transition(:infection, :S, :I; acquisition=true),
                                  Transition(:recovery, :I, :S)]; infectious=[:I])
  T = log(4.0)
  never = History(graph, [:S], (0.0, T))
  infectious = History(graph, [:S], (0.0, T), [Event(1, 1, :infection, 0.5)])
  recovered = History(graph, [:S], (0.0, T), [Event(1, 1, :infection, 0.5),
                                             Event(2, 1, :recovery, 1.0)])
  visits = [(1, T)]
  law = VisitSchedule(visits; sensitivity=0.8, specificity=0.9)

  # With both rates fixed at 0.5, the paths fall into three observation classes.
  p_never = exp(-0.5 * T)
  p_infectious = -expm1(-T) / 2
  p_recovered = 1 - p_never - p_infectious
  @test p_never ≈ 1 / 2
  @test p_infectious ≈ 3 / 8
  @test p_recovered ≈ 1 / 8
  negative(h, schedule) = exp(observation_loglikelihood(h, schedule, [false]))
  p_neg_infectious = p_infectious * negative(infectious, law)
  p_neg_never = p_never * negative(never, law)
  p_neg_recovered = p_recovered * negative(recovered, law)
  p_negative = p_neg_infectious + p_neg_never + p_neg_recovered
  @test p_negative ≈ 51 / 80
  @test p_neg_infectious / p_negative ≈ 2 / 17
  @test (p_neg_infectious + p_neg_recovered) / p_negative ≈ 5 / 17
  @test p_neg_never / p_negative ≈ 12 / 17
  for h in (never, infectious, recovered)
    @test negative(h, law) + exp(observation_loglikelihood(h, law, [true])) ≈ 1
  end

  conditional = VisitSchedule(visits; sensitivity=0.8, specificity=0.9, missed=[true])
  @test isequal(observe(rng, infectious, conditional), [missing])
  @test observation_loglikelihood(infectious, conditional, [false]) == -Inf
  missed_weight(h) = exp(observation_loglikelihood(h, conditional, [missing]))
  @test all(h -> missed_weight(h) == 1, (infectious, recovered, never))
  p_missing = p_infectious * missed_weight(infectious) + p_never * missed_weight(never) +
              p_recovered * missed_weight(recovered)
  @test p_infectious * missed_weight(infectious) / p_missing ≈ 3 / 8

  # Check both the state at a transition and the distinction between a missed
  # test and an individual with no scheduled coverage.
  mixed = VisitSchedule([(1, 0.5), (1, 1.0), (1, T)]; missed=[false, false, true])
  @test isequal(observe(rng, recovered, mixed), [true, false, missing])
  @test observation_loglikelihood(recovered, mixed, [true, false, missing]) == 0
  @test observation_loglikelihood(recovered, mixed, [false, false, missing]) == -Inf
  uncovered = VisitSchedule(Tuple{Int,Float64}[])
  @test isempty(observe(rng, recovered, uncovered))
  @test observation_loglikelihood(recovered, uncovered, Bool[]) == 0
  @test observation_loglikelihood(never, law, Bool[]) == -Inf

  uncertain = VisitSchedule(visits; missed=(i,t,p) -> p.missed,
                            sensitivity=(i,t,p) -> p.sensitivity, specificity=0.9)
  p = (missed=0.25, sensitivity=0.8)
  for h in (never, infectious)
    probs = [exp(observation_loglikelihood(h, uncertain, [datum], p)) for datum in (true, false, missing)]
    @test probs[3] ≈ 0.25
    @test sum(probs) ≈ 1
  end
  @test observation_loglikelihood(never, VisitSchedule(visits; specificity=1e-20), [false]) ≈ log(1e-20)
  @test_throws ArgumentError VisitSchedule(visits; missed=[true, false])
  @test_throws ArgumentError observe(rng, never, VisitSchedule([(1, T + 1)]))
  @test_throws ArgumentError observe(rng, never, VisitSchedule(visits; positive_states=[:infectious]))
end

@testset "Delayed report ascertainment and coverage" begin
  rng = MersenneTwister(512)
  graph = DiseaseGraph([:S, :I], [Transition(:infection, :S, :I; acquisition=true),
                                  Transition(:recovery, :I, :S)]; infectious=[:I])
  h = History(graph, [:S, :S, :S], (0.0, 8.0), [Event(1, 1, :infection, 1.0),
                                                 Event(2, 2, :infection, 2.0),
                                                 Event(3, 1, :recovery, 4.0),
                                                 Event(4, 1, :infection, 5.0)])
  no_events = History(graph, [:S, :S, :S], (0.0, 8.0))
  delay = Exponential(2.0)
  detection = 0.65
  silent = Report[]
  complete = Dict(1 => [(0.0, 8.0)], 3 => [(0.0, 8.0)])

  law = DelayedReports([:infection], complete; delay=delay, detection=detection)
  likelihood(law, data) = exp(observation_loglikelihood(h, law, data))
  @test likelihood(law, silent) ≈ 1 - detection * cdf(delay, 7.0)
  @test likelihood(law, [Report(1, 2.0)]) ≈ detection * pdf(delay, 1.0)
  @test likelihood(law, silent) + detection * cdf(delay, 7.0) ≈ 1
  @test likelihood(law, [Report(2, 3.0)]) == 0 # No coverage.
  @test likelihood(law, [Report(3, 3.0)]) == 0 # Coverage and no onset.
  @test likelihood(law, [Report(1, 8.1)]) == 0 # Beyond follow-up.
  @test likelihood(law, [Report(1, 0.5)]) == 0 # Before onset.
  @test likelihood(law, [Report(1, 2.0), Report(1, 5.5)]) == 0
  @test observation_loglikelihood(no_events, law, silent) == 0
  @test isempty(observe(rng, no_events, law))

  interrupted = Dict(1 => [(5.0, 7.0), (0.0, 2.0), (1.25, 2.0)])
  gap = DelayedReports([:infection], interrupted; delay=delay, detection=detection)
  @test likelihood(gap, silent) ≈ 1 - detection * (cdf(delay, 1) + cdf(delay, 6) - cdf(delay, 4))
  @test likelihood(gap, [Report(1, 3.0)]) == 0
  @test likelihood(gap, [Report(1, 5.5)]) ≈ detection * pdf(delay, 4.5)

  late = DelayedReports([:infection], Dict(1 => [(2.0, 8.0)]); delay=delay, detection=detection)
  @test likelihood(late, silent) ≈ 1 - detection * (cdf(delay, 7) - cdf(delay, 1))
  @test likelihood(late, [Report(1, 1.9)]) == 0
  censored = DelayedReports([:infection], complete; delay=Uniform(7.1, 10.0))
  @test isempty(observe(rng, h, censored))
  @test likelihood(censored, silent) == 1
  long_followup = History(graph, [:S], (0.0, 1001.0), [Event(1, 1, :infection, 1.0)])
  tail = DelayedReports([:infection], Dict(1 => [(0.0, 1001.0)]); delay=Exponential(1.0))
  @test observation_loglikelihood(long_followup, tail, silent) ≈ -1000.0
  @test_throws ArgumentError observe(rng, h, DelayedReports([:onset], complete; delay=delay))
  @test_throws ArgumentError observe(rng, h, DelayedReports([:infection], complete; delay=delay,
                                                          suppress_on=[:removal]))

  suppressed = DelayedReports([:infection], complete; delay=delay, detection=detection,
                              suppress_on=[:recovery])
  @test likelihood(suppressed, silent) ≈ 1 - detection * cdf(delay, 3.0)
  @test likelihood(suppressed, [Report(1, 4.0)]) == 0
  @test likelihood(suppressed, [Report(1, 5.5)]) == 0
  suppressed_late = DelayedReports([:infection], complete; delay=Uniform(3.1, 4.0),
                                  suppress_on=[:recovery])
  @test isempty(observe(rng, h, suppressed_late))
  @test likelihood(suppressed_late, silent) == 1

  forced = DelayedReports([:infection], complete; delay=delay, detection=detection,
                          suppress_on=[:recovery], force=true)
  @test likelihood(forced, silent) ≈ 1 - detection
  @test likelihood(forced, [Report(1, 2.0)]) ≈ detection * pdf(delay, 1.0) / cdf(delay, 3.0)
  @test likelihood(forced, [Report(1, 4.1)]) == 0
  forced_gap = DelayedReports([:infection], interrupted; delay=delay, detection=detection,
                              suppress_on=[:recovery], force=true)
  @test likelihood(forced_gap, silent) ≈ 1 - detection * cdf(delay, 1.0) / cdf(delay, 3.0)
  forced_draw = DelayedReports([:infection], complete; delay=delay, suppress_on=[:recovery], force=true)
  data = observe(rng, h, forced_draw)
  @test length(data) == 1
  @test data[1].individual == 1 && 1.0 <= data[1].time < 4.0
  @test isfinite(observation_loglikelihood(h, forced_draw, data))
  @test likelihood(forced_draw, silent) == 0
  impossible = DelayedReports([:infection], complete; delay=Uniform(3.1, 4.0),
                             suppress_on=[:recovery], force=true)
  @test likelihood(impossible, silent) == 0
  @test_throws ArgumentError observe(rng, h, impossible)

  ascertainment = DelayedReports([:infection], complete;
    delay=(history, onset, p) -> Exponential(p.mean_delay),
    detection=(history, onset, p) -> p.detection[onset.individual])
  p = (mean_delay=2.0, detection=[detection, 0.0, 0.0])
  @test observation_loglikelihood(h, ascertainment, silent, p) ≈ observation_loglikelihood(h, law, silent)
end

@testset "Forced delays with very small conditioning probability" begin
  # Here log F(t) = -1/t. F(limit) underflows but the conditional law is proper.
  graph = DiseaseGraph(:SIS)
  delay = GeneralizedExtremeValue(1.0, 1.0, 1.0)
  law = DelayedReports([:acquire], Dict(1 => [(0.0, 2.0)]);
                       delay=delay, suppress_on=[:recover], force=true)
  path(stop) = History(graph, [:S], (0.0, 2.0),
    [Event(1, 1, :acquire, 1.0), Event(2, 1, :recover, stop)])
  stop = 1.001
  h = path(stop)
  @test cdf(delay, stop - 1.0) == 0.0
  rng = MersenneTwister(4)
  expected = 1.0 + inv(inv(stop - 1.0) + randexp(copy(rng)))
  data = observe(rng, h, law)
  @test length(data) == 1
  @test 1.0 < data[1].time < stop
  @test data[1].time ≈ expected atol=1e-14 rtol=0
  @test isfinite(observation_loglikelihood(h, law, data))
  @test observation_loglikelihood(h, law, Report[]) == -Inf
  @test_throws ArgumentError observe(rng, path(nextfloat(1.0)), law)

  pop = Population(DataFrame(id=[1]))
  unit(p, pop, i) = 1.0
  rf = RiskFunctions{SIR}(unit, unit, (p, pop, i, j) -> 1.0, unit, unit)
  rp = RiskParameters{SIR}(fill(Float64[], 5)...)
  sim = Simulation(pop, [:S], rf, rp)
  sim.events.infection[1] = 1.0
  sim.events.removal[1] = stop
  compact = observe(MersenneTwister(4), sim, delay, Exponential(); force=true)
  @test compact.infection[1] ≈ expected atol=1e-14 rtol=0
  @test_throws ArgumentError observe(rng, sim, Uniform(1.0, 2.0), Exponential(); force=true)
  regular = Exponential(0.4)
  ordinary = 1.0 + rand(copy(rng), truncated(regular, 0.0, stop - 1.0))
  @test observe(rng, sim, regular, Exponential(); force=true).infection[1] == ordinary
end

@testset "Forced discrete reports include removal and reject zero mass" begin
  pop = Population(DataFrame(id=[1]))
  unit(p, pop, i) = 1.0
  rf = RiskFunctions{SIR}(unit, unit, (p, pop, i, j) -> 1.0, unit, unit)
  rp = RiskParameters{SIR}(fill(Float64[], 5)...)
  sim = Simulation(pop, [:S], rf, rp)
  sim.events.infection[1] = 1.0
  sim.events.removal[1] = 3.0
  rng = MersenneTwister(574)
  immediate = Binomial(1, 0.0)
  # Neither distribution can report in [1, 3]. A quantile at probability
  # zero can look like a feasible report even though its mass is zero.
  for delay in (Binomial(4, 1.0), Categorical([0.0, 0.0, 1.0]))
    @test_throws ArgumentError observe(rng, sim, delay, immediate; force=true)
    @test isnan(observe(rng, sim, delay, immediate).infection[1])
  end
  # The first two atoms lie at the onset and one day after it. Both
  # remain possible and the third atom falls after removal.
  sim.events.removal[1] = 2.5
  sample = [observe(rng, sim, Binomial(2, 0.25), immediate; force=true).infection[1]
            for k in 1:128]
  @test Set(sample) == Set([1.0, 2.0])
  sim.events.removal[1] = 3.0
  endpoint = Binomial(2, 1.0)
  @test observe(rng, sim, endpoint, immediate; force=true).infection == [3.0]
  @test isnan(observe(rng, sim, endpoint, immediate).infection[1])
  sim.events.removal[1] = 1.5
  @test observe(rng, sim, Binomial(2, 0.25), immediate; force=true).infection == [1.0]
end

@testset "Forced integer reports below probability-scale precision" begin
  # In a Poisson law the ratio P(k-1) / P(k) is k/λ. Starting at the
  # final atom avoids the underflow in the unconditional probabilities.
  for (λ, lastday) in ((1000.0, 2), (3000.0, 1000))
    delay = Poisson(λ)
    @test isfinite(logpdf(delay, lastday))
    @test cdf(delay, lastday) == 0.0
    weights = ones(lastday + 1)
    for k in lastday:-1:1
      weights[k] = weights[k+1] * k / λ
    end
    cumulative = cumsum(weights) ./ sum(weights)
    rng = MersenneTwister(713)
    reference = copy(rng)
    expected = [searchsortedfirst(cumulative, exp(-randexp(reference))) - 1 for _ in 1:64]
    actual = [Pathogen._course_report_time(rng, delay, 1.0, lastday + 1.25) - 1.0 for _ in 1:64]
    @test actual == expected
    @test rand(rng) == rand(reference)
  end
end

@testset "Custom observation support" begin
  graph = DiseaseGraph([:at_risk, :isolated], [Transition(:isolation, :at_risk, :isolated)])
  h = History(graph, [:at_risk], (0.0, 2.0), [Event(1, 1, :isolation, 1.0)])
  law = CallbackObservation((rng, history, p) -> state_at(history, 1, p.time),
                            (history, datum, p) -> 0.0;
                            support=(history, datum, p) -> state_at(history, 1, p.time) == datum)
  p = (time=2.0,)
  observed = observe(MersenneTwister(5), h, law, p)
  @test observed == :isolated
  @test observation_loglikelihood(h, law, observed, p) == 0
  @test observation_loglikelihood(h, law, :at_risk, p) == -Inf
end

@testset "Reports over recurrent episodes and independent visits" begin
  h = History(DiseaseGraph(:SIS), [:S], (0, 5), [
    Event(17, 1, :acquire, 1), Event(28, 1, :recover, 2), Event(42, 1, :acquire, 3)])
  coverage = Dict(1 => [(0, 5)])
  law = DelayedReports([:acquire], coverage; recurrent=true, delay=Uniform(0, 4), detection=0.6)
  # First onset has four days of surveillance and the second has two.
  silent1, silent2, density = 0.4, 0.7, 0.6 / 4
  mass(data) = exp(observation_loglikelihood(h, law, data))
  @test mass(Report[]) ≈ silent1 * silent2
  @test mass([Report(1, 3.5; occurrence=2)]) ≈ density * silent1
  @test mass([Report(1, 3.5)]) ≈ density * (silent1 + silent2)
  @test mass([Report(1, 3.5), Report(1, 4)]) ≈ 2density^2
  @test mass([Report(1, 4, 1), Report(1, 3.5)]) ≈ density^2
  @test mass([Report(1, 3.5, 1), Report(1, 4, 1)]) == 0
  @test mass([Report(1, 2, 2)]) == 0
  @test mass([Report(1, 2, 3)]) == 0
  first_only = DelayedReports([:acquire], coverage; delay=Uniform(0, 4), detection=0.6)
  @test exp(observation_loglikelihood(h, first_only, Report[])) ≈ silent1
  visits = VisitSchedule([(1, 2), (1, 3)]; sensitivity=0.8, specificity=0.9)
  joint = IndependentObservations(visits, law)
  @test exp(observation_loglikelihood(h, joint, ([false,true], Report[]))) ≈
        silent1 * silent2 * 0.9 * 0.8
  @test_throws DimensionMismatch observation_loglikelihood(h, joint, ([false,true],))
  generated = observe(MersenneTwister(11), h, joint)
  @test all(r -> r.occurrence in (1,2), generated[2])
  @test isfinite(observation_loglikelihood(h, joint, generated))
  suppressed = DelayedReports([:acquire], coverage; delay=Uniform(0,4), recurrent=true,
                               suppress_on=[:recover], force=true)
  @test exp(observation_loglikelihood(h, suppressed, [Report(1, 1.5, 1)])) ≈ 0.5
end

@testset "Match unlabelled reports in date order with a known episode" begin
  events = [Event(k, 1, isodd(k) ? :acquire : :recover, k) for k in 1:9]
  h = History(DiseaseGraph(:SIS), [:S], (0, 11), events)
  law = DelayedReports([:acquire], Dict(1 => [(0, 11)]); recurrent=true,
                       delay=Uniform(0, 4), detection=0.6)
  mass(data) = exp(observation_loglikelihood(h, law, data))
  # One report has a known episode. The others are out of order.
  # Day 3 could be a delayed report or coincide with the next onset.
  known = Report(1, 6.8, 3)
  data = [Report(1, 9.5), known, Report(1, 3.0), Report(1, 8.0)]
  reference = 0.0
  for a in 1:5, b in 1:5, c in 1:5
    allunique((a, b, c, 3)) || continue
    reference += mass([Report(1, 9.5, a), known, Report(1, 3.0, b), Report(1, 8.0, c)])
  end
  @test reference > 0
  @test mass(data) ≈ reference
  @test mass(reverse(data)) ≈ reference
  @test mass([Report(1, 1.5), Report(1, 2.5)]) == 0
end

@testset "Singular delay density and impossible report assignments" begin
  events = [Event(k, 1, isodd(k) ? :acquire : :recover, k) for k in 1:7]
  push!(events, Event(8, 2, :acquire, 8))
  h = History(DiseaseGraph(:SIS), [:S, :S], (0, 9), events)
  law = DelayedReports([:acquire], Dict(i => [(0, 9)] for i in 1:2);
                       recurrent=true, delay=Gamma(0.5, 1), detection=0.5)
  score(data) = observation_loglikelihood(h, law, data)
  # The second onset coincides with the first report. More than one
  # assignment of the later report permits this zero delay.
  @test score([Report(1, 3), Report(1, 8)]) == Inf
  @test score([Report(1, 3, 2), Report(1, 4, 3)]) == -Inf
  @test score([Report(1, 3), Report(2, 7)]) == -Inf
end

@testset "A simulated report must have a representable delay" begin
  t = 2.0^53
  graph = DiseaseGraph(SI)
  h = History(graph, [:S], (t, t+8), [Event(1, 1, :infection, t+2)])
  law = DelayedReports([:infection], Dict(1=>[(t,t+8)]); delay=Uniform(1.0,1.5), detection=1.0)
  @test_throws ArgumentError observe(StableRNG(72), h, law)
end
