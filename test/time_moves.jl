function operator_draw(fit, h, links=nothing)
  problem = fit.problem
  p = problem.parameters
  score = replay(problem.model, h, p; sources=links, law=problem.law,
                 data=problem.data, priors=problem.priors)
  @test isfinite(sum(score))
  return HistoryDraw(h, p, links, score)
end

operator_scores_match(a, b) = all(name -> getproperty(a, name) ≈ getproperty(b, name),
                                    (:epidemic, :source, :observation, :prior, :genetic))

function check_time_quadrature(fit, draw, e)
  problem, h = fit.problem, draw.history
  work = Pathogen.LikelihoodWorkspace(problem.model)
  lower, upper = Pathogen._conditional_time_bounds(problem, h, e)
  pieces = Pathogen._time_pieces(problem, draw, work, e, lower, upper)
  segments = Pathogen._time_segments(pieces)
  function density(t)
    changed = retime(h, e.id, t)
    updated = HistoryDraw(changed, draw.parameters, draw.sources, draw.score)
    return exp(sum(replay(fit, updated)) - sum(draw.score))
  end
  function integral(left, right)
    step = (right - left) / 96
    return step * sum(density(left + (k - 0.5) * step) for k in 1:96)
  end
  masses = [integral(piece.left, piece.right) for piece in pieces]
  peak = first(segments).logmass
  actual = zeros(length(pieces))
  for s in segments
    k = findfirst(piece -> piece.left == s.left, pieces)
    actual[k] = exp(Pathogen._log_difference(s.logmass, peak))
    for u in (0.1, 0.55, 0.9)
      t = Pathogen._truncated_exponential_time(s.left, s.right, s.slope, u)
      cdf = integral(s.left, t) / masses[k]
      @test cdf ≈ (s.slope > 0 ? 1 - u : u) atol=2e-5
    end
  end
  @test actual ./ sum(actual) ≈ masses ./ sum(masses) atol=2e-5
  return pieces, masses
end

@testset "Time conditional with latency, gaps, visits and retained parent" begin
  graph = DiseaseGraph([:susceptible, :latent, :infectious, :removed],
    [Transition(:expose, :susceptible, :latent; acquisition=true),
     Transition(:incubate, :latent, :infectious),
     Transition(:remove, :infectious, :removed)]; infectious=[:infectious])
  initial = [:susceptible, :susceptible, :susceptible, :infectious]
  incubation(p, pop, i, states, period) = period == 2 ? 0.0 : period == 1 ? 0.7 : 1.2
  rates = (expose=SourceRates(0.2, fill(0.9, 4, 4)), incubate=incubation, remove=0.4)
  model = EpidemicModel(TNILM, graph, Population(DataFrame(id=1:4)), initial, (0, 4), rates;
                        changes=[0.9, 1.3, 2.05])
  h = History(graph, initial, model.window,
              [Event(11, 1, :expose, 0.25), Event(12, 1, :incubate, 0.6),
               Event(13, 1, :remove, 2.75), Event(21, 2, :expose, 1.8),
               Event(22, 2, :incubate, 1.95), Event(23, 2, :remove, 3.25)])
  links = [Transmission(EpisodeID(1,11), EpisodeID(4,0)),
           Transmission(EpisodeID(2,21), EpisodeID(1,11))]
  law = VisitSchedule([(1, 0.75), (1, 1.5), (1, 2.0)]; positive_states=[:infectious],
                      sensitivity=0.8, specificity=0.9)
  fit = MCMC(model, law, [false, true, true]; fixed_paths=Dict(i=>events_for(h,i) for i in 2:4),
             constraints=[EventWindow(1, :expose, 0.25), EventWindow(1, :remove, 2.75),
                          EventWindow(1, :incubate, 0.4, 2.6)])
  draw = operator_draw(fit, h, links)
  pieces, masses = check_time_quadrature(fit, draw, h.events[2])
  @test any(piece -> piece.left == 0.9 && piece.right == 1.3, pieces)
  @test all(masses[k] == 0 for (k, piece) in enumerate(pieces)
            if piece.left == 0.9 || piece.left >= 1.8)
  @test Pathogen._move_kind(EventTimeGibbs(), fit.problem) === :gibbs
  rng = StableRNG(4731)
  work = Pathogen.LikelihoodWorkspace(model)
  updated = [apply_move(rng, EventTimeGibbs(), fit.problem, draw, work) for _ in 1:18]
  @test any(d -> d.history.events != h.events, updated)
  @test all(d -> d.sources == links && operator_scores_match(d.score, replay(fit, d)), updated)
  @test all(d -> all(e.time < 1.8 for e in events_for(d.history, 1) if e.id == 12), updated)
end

@testset "Time conditional for a recurrent marginal graph" begin
  graph = DiseaseGraph([:susceptible, :infectious],
    [Transition(:acquire, :susceptible, :infectious; acquisition=true),
     Transition(:recover, :infectious, :susceptible)]; infectious=[:infectious])
  initial = [:susceptible, :susceptible]
  acquire(p, pop, i, states, period) = 0.3period + 1.25 * (states[3-i] == :infectious)
  model = EpidemicModel(ILM, graph, Population(DataFrame(id=1:2)), initial, (0, 2.8),
                        (acquire=acquire, recover=0.7); changes=[1.35])
  h = History(graph, initial, model.window,
              [Event(31, 1, :acquire, 0.2), Event(32, 1, :recover, 0.8),
               Event(33, 1, :acquire, 1.2), Event(34, 1, :recover, 2.4),
               Event(41, 2, :acquire, 0.5), Event(42, 2, :recover, 1.9)])
  law = VisitSchedule([(1, 1.0), (1, 1.7)]; positive_states=[:infectious],
                      sensitivity=0.8, specificity=0.9)
  constraint = EventWindow(1, :acquire, 0.9, 2.0; occurrence=2)
  fit = MCMC(model, law, [false, true]; fixed_paths=Dict(2=>events_for(h,2)), constraints=[constraint])
  e = first(e for e in h if e.id == 33)
  pieces, masses = check_time_quadrature(fit, operator_draw(fit, h), e)
  @test first(pieces).left == 0.9
  @test last(pieces).right == 2.0
  @test all(masses .> 0)
end

@testset "A bystander's external pressure cancels in the time conditional" begin
  pop = Population(DataFrame(id=1:2))
  for pair in ([0.0 2.0; 0.0 0.0], (p, pop, i, j, states, period) -> 2.0)
    m = EpidemicModel(ILM, SI, pop, [:S, :S], (0, 1),
                      (infection=SourceRates([1.0, 1e20], pair),))
    h = History(m.graph, m.initial, m.window, [Event(3, 1, :infection, 0.25)])
    fit = MCMC(m; fixed_paths=Dict(2=>Event[]))
    d = operator_draw(fit, h)
    pieces = Pathogen._time_pieces(fit.problem, d, LikelihoodWorkspace(m), first(h), 0.0, 1.0)
    # The log density is -t - 2(1-t) up to a constant. Rounding
    # 1e20 + 2 before differencing would reverse the slope.
    @test first(Pathogen._time_segments(pieces)).slope == 1.0
  end
end

@testset "Very different risk scales in the time conditional" begin
  function slope(model, event)
    h = History(model.graph, model.initial, model.window, [event])
    fit = MCMC(model)
    d = operator_draw(fit, h)
    pieces = Pathogen._time_pieces(fit.problem, d, LikelihoodWorkspace(model), event, model.window...)
    return first(Pathogen._time_segments(pieces)).slope
  end

  # Two very different hazards still apply to person 1 after person 2's
  # removal. Their contributions cancel, leaving the unit removal rate.
  pop = Population(DataFrame(id=1:3))
  weight(p, pop, i, j, s, k) = j == 3 ? 1e20 : 0.0
  rates = (infection=SourceRates([1e40, 0.0, 0.0], weight), removal=[0.0, 1.0, 0.0])
  m = EpidemicModel(ILM, SIR, pop, [:S, :I, :I], (0, 1), rates)
  @test slope(m, Event(1, 2, :removal, 0.25)) == -1.0

  # An intermediate sum can overflow even when the true total is finite.
  top = floatmax(Float64)
  unit = top - prevfloat(top)
  pressure(p, pop, i, j, s, k) = i == 2 ? 1.5unit : 0.0
  rates = (infection=SourceRates([top - 2unit, 0.5unit, 0.0], pressure), removal=1.0)
  m = EpidemicModel(ILM, SIR, pop, [:S, :S, :I], (0, 1e-308), rates)
  @test slope(m, Event(1, 3, :removal, 5e-309)) == -1.5unit

  # The jump and reference replay must use the same factorized pressure.
  weights = [0.0, prevfloat(1.0), 5 * 2.0^-56, 5 * 2.0^-56]
  rates = (infection=SourceRates(0.0, FactorizedRates(top, weights)),)
  m = EpidemicModel(ILM, SI, Population(DataFrame(id=1:4)), [:S,:I,:I,:I], (0, 1e-308), rates)
  event = Event(1, 1, :infection, 5e-309)
  @test slope(m, event) == -top
  fit = MCMC(m)
  start!(StableRNG(24), fit; history=History(m.graph, m.initial, m.window, [event]))
  iterate!(fit, 3; moves=(EventTimeGibbs(),))
  @test all(d -> d.score ≈ replay(fit, d), first(fit.markov_chains).draws)
end

@testset "Truncated exponential inversion and nonlinear time correction" begin
  drawtime = Pathogen._truncated_exponential_time
  @test drawtime(0.0, 1.0, 0.0, 0.25) == 0.25
  @test drawtime(0.0, 1e300, -1.0, 0.25) ≈ -log(0.75)
  @test drawtime(-1e300, 0.0, 1.0, 0.25) ≈ log(0.75)
  @test drawtime(0.0, 1e300, -1e300, 0.25) ≈ -log(0.75) / 1e300 rtol=1e-12
  huge = Pathogen._TimePiece(0.0, 1e300, Pathogen._RateSum(-1e300, 0.0), 0.0, 0.0, 0.0)
  segments = Pathogen._time_segments([huge])
  @test length(segments) == 1
  @test 0 < Pathogen._draw_conditional_time(StableRNG(4730), segments) < 1e-299

  graph = DiseaseGraph(SI)
  model = EpidemicModel(ILM, graph, Population(DataFrame(id=[1])), [:S], (0, 1),
                        (infection=0.7,))
  h = History(graph, model.initial, model.window, [Event(1, 1, :infection, 0.1)])
  success(h) = -1e9 * abs(first(h).time - 0.1)
  law = CallbackObservation((rng, h, p) -> log(rand(rng)) < success(h),
                           (h, data, p) -> data ? success(h) : log(-expm1(success(h))))
  fit = MCMC(model, law, true)
  draw = operator_draw(fit, h)
  work = Pathogen.LikelihoodWorkspace(model)
  rng = StableRNG(4732)
  @test Pathogen._move_kind(EventTimeGibbs(), fit.problem) === :mh
  @test all(apply_move(rng, EventTimeGibbs(), fit.problem, draw, work) === draw for _ in 1:8)
end

@testset "The first-jump normalizer follows the proposed order" begin
  graph = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:3))
  initial = [:S, :S, :I]
  # Person 1 can go before, between or after both fixed jumps. Pressure
  # changes exactly at the first fixed jump, so its denominator depends
  # on the proposed order as well as the period.
  spark(p, pop, i, states, period) = 0.2 * (i + period)
  m = EpidemicModel(TNILM, graph, pop, initial, (0, 2),
      (acquire=SourceRates(spark, fill(0.35, 3, 3)), recover=0.4);
      changes=[0.2, 0.6, 1.75], conditioning=:first_event)
  h = History(graph, initial, m.window, [Event(12, 1, :acquire, 1.0),
              Event(9, 2, :acquire, 0.6), Event(6, 3, :recover, 1.4)])
  links = [Transmission(EpisodeID(2, 9), EpisodeID(3, 0)),
           Transmission(EpisodeID(1, 12), nothing)]
  fit = MCMC(m, VisitSchedule([(1, 0.8)]; sensitivity=0.8, specificity=0.9), [false];
             fixed_paths=Dict(i=>events_for(h,i) for i in 2:3), event_roster=h)
  d = operator_draw(fit, h, links)
  pieces, masses = check_time_quadrature(fit, d, h.events[2])
  @test all(>(0), masses)
  @test first(pieces).slope.main > 0 && last(pieces).slope.main < 0
  next = apply_move(StableRNG(42), EventTimeGibbs(), fit.problem, d, LikelihoodWorkspace(m))
  @test next.history.events != h.events
  @test operator_scores_match(next.score, replay(fit, next))

  # With just one finite jump neither endpoint contributes survival.
  single = History(graph, initial, m.window, [Event(12, 1, :acquire, 1.0)])
  fit = MCMC(m, fit.problem.law, fit.problem.data; event_roster=single,
             fixed_paths=Dict(2=>Event[],3=>Event[]))
  pieces, masses = check_time_quadrature(fit, operator_draw(fit, single, links[2:2]), first(single))
  @test all(piece -> Pathogen._value(piece.slope) == 0, pieces)
end
