struct ClockShiftTestRNG <: AbstractRNG
  tape::Vector{Float64}
end
Random.rand(rng::ClockShiftTestRNG) = popfirst!(rng.tape)

# Draw one displacement, one rounding offset per date and one clock offset.
clock_tape(u, tail...; dates=4) =
  ClockShiftTestRNG(vcat([u], fill(0.5, dates + 1), Float64[tail...]))

function clock_shift_fixture(; extra=EventWindow[], estimated=true, timed=false,
                             lower=0.5, prior=LogNormal(0.1, 0.45))
  g, initial, span = DiseaseGraph(:SEIRS), [:S, :S, :I, :S], (0., 5.)
  h = History(g, initial, span, [
    Event(11, 1, :acquire, 1.), Event(12, 1, :progress, 1.25),
    Event(13, 1, :recover, 4.), Event(21, 2, :acquire, 2.),
    Event(22, 2, :progress, 2.25), Event(23, 2, :recover, 4.5),
    Event(41, 4, :acquire, 2.75), Event(42, 4, :progress, 3.),
    Event(43, 4, :recover, 4.75)])
  samples = [SequenceSample(1, 1, timed ? 1.125 : 3.5, RNASeq("AA")),
             SequenceSample(2, 2, 3.5, RNASeq("CA")),
             SequenceSample(4, 4, 3.5, RNASeq("GA"))]
  snapshot = GeneticData(p -> JC69(p.mutation), samples)
  spark(p, pop, i, states, time) = 0.2 + 0.1 * p.mutation
  rates = (acquire=SourceRates(spark, fill(0.3, 4, 4)), progress=0.6, recover=0.5, wane=0.4)
  model = EpidemicModel(PhyloILM, g, Population(DataFrame(id=1:4)), initial, span, rates;
                        genetics=snapshot)
  law = CallbackObservation((rng, h, p) -> nothing,
    (h, data, p) -> -12 * (first(events_for(h, 1)).time - 1) - 0.25 * p.mutation)
  windows = [EventWindow(1, :acquire, lower, 2.), EventWindow(2, :progress, 1.75, 3.5)]
  priors = estimated ? (mutation=prior,) : NamedTuple()
  fit = MCMC(model, law; hidden=[1, 2], constraints=vcat(windows, extra),
             parameters=(mutation=1.,), priors=priors)
  a, b, c, d = EpisodeID(1, 11), EpisodeID(2, 21), EpisodeID(3, 0), EpisodeID(4, 41)
  links = [Transmission(a, c), Transmission(b, a), Transmission(d, b)]
  start!(StableRNG(630), fit; history=h, sources=links)
  return fit, first(fit.markov_chains).current
end

@testset "Joint time and clock density" begin
  fit, old = clock_shift_fixture()
  problem = fit.problem
  work = LikelihoodWorkspace(problem.model)
  move = ClockShift(:mutation; slope=4log(2), width=0.75, people=[2, 1])
  selected = Pathogen._clock_events(problem, old.history, Pathogen._clock_people(move, problem))
  @test Set(keys(selected)) == Set((11, 12, 21, 22))
  # The displacement d=1/4 goes from (-1/2, 3/4) to (-3/4, 3/4).
  # The clock doubles, so the Jacobian is 2 in natural rate coordinates.
  (_, clock), correction = Pathogen._draw_clock_shift(clock_tape(0.6), move, problem,
                                                        old.history, selected, 1.0)
  @test clock == 2
  @test correction ≈ log(2 * 1.25 / 1.50)

  next = apply_move(clock_tape(0.6, 0.), move, problem, old, work)
  @test work.outcome === :accepted
  @test next.parameters == (mutation=2.,)
  expected = Dict(11 => 1.25, 12 => 1.5, 21 => 2.25, 22 => 2.5)
  @test Dict(e.id => e.time for e in next.history) ==
        merge(Dict(e.id => e.time for e in old.history), expected)
  @test next.sources == old.sources
  @test next.score ≈ replay(fit, next)
  @test all(k -> getproperty(next.score, k) != getproperty(old.score, k), fieldnames(HistoryScore))

  ((back, rate), inverse_correction) = Pathogen._draw_clock_shift(clock_tape(1/3), move, problem,
                                                                   next.history, selected, 2.0)
  @test back.events == old.history.events && rate == 1.0
  @test inverse_correction ≈ -correction
  @test Pathogen._clock_events(problem, next.history, fit.problem.hidden) == selected
  # Start from replay scores and bracket the MH threshold to test the target,
  # asymmetric proposal densities and Jacobian together.
  alpha = exp(sum(replay(fit, next)) - sum(replay(fit, old))) * 2 * 1.25 / 1.50
  @test 0 < alpha < 1
  @test apply_move(clock_tape(0.6, alpha * 1.001), move, problem, old, work) === old
  @test work.outcome === :rejected
  accepted = apply_move(clock_tape(0.6, alpha * 0.999), move, problem, old, work)
  @test work.outcome === :accepted && accepted.score ≈ next.score
  restored = apply_move(clock_tape(1/3, 0.), move, problem, next, work)
  @test restored.history.events == old.history.events && restored.parameters == old.parameters
  @test restored.sources == old.sources && restored.score ≈ replay(fit, restored)

  power_zero = Pathogen._with_target(problem, GeneticTarget(0.0))
  alpha_zero = alpha * exp(old.score.genetic - next.score.genetic)
  @test 0 < alpha_zero < 1
  @test apply_move(clock_tape(0.6, alpha_zero * 1.001), move, power_zero, old, work) === old
  @test work.outcome === :rejected
  accepted = apply_move(clock_tape(0.6, alpha_zero * 0.999), move, power_zero, old, work)
  @test work.outcome === :accepted && accepted.score ≈ next.score

  opposite = ClockShift(:mutation; slope=-4log(2), width=0.75)
  decreased = apply_move(clock_tape(0.6, 0.), opposite, problem, old, work)
  @test decreased.parameters == (mutation=0.5,)
  @test decreased.history.events == next.history.events
  @test decreased.score ≈ replay(fit, decreased)

  iterate!(StableRNG(664), fit, 4; moves=(move,))
  @test first(move_diagnostics(fit).kind) === :mh
  @test all(draw -> draw.score ≈ replay(fit, draw), first(fit.markov_chains).draws)
end

@testset "ClockShift constraints and unsupported proposals" begin
  @test_throws ArgumentError ClockShift(slope=0)
  @test_throws ArgumentError ClockShift(slope=Inf)
  @test_throws ArgumentError ClockShift(slope=1, width=0)
  @test_throws ArgumentError ClockShift(slope=1, people=(1, 1))
  @test_throws ArgumentError ClockShift(slope=1, people=[0])
  @test_throws ArgumentError ClockShift(slope=1, people=Int[])
  rng = ClockShiftTestRNG(Float64[])
  fit, old = clock_shift_fixture()
  m = fit.problem.model
  work = LikelihoodWorkspace(m)
  @test_throws ArgumentError apply_move(rng, ClockShift(slope=1), fit.problem, old, work)
  @test_throws ArgumentError apply_move(rng, ClockShift(:mutation; slope=1, people=(1, 4)),
                                         fit.problem, old, work)
  fixed, fixed_draw = clock_shift_fixture(estimated=false)
  move = ClockShift(:mutation; slope=4log(2), width=0.75)
  @test_throws ArgumentError apply_move(rng, move, fixed.problem, fixed_draw, work)

  pinned, pinned_draw = clock_shift_fixture(extra=[EventWindow(1, :progress, 1.25)])
  @test Set(keys(Pathogen._clock_events(pinned.problem, pinned_draw.history, (1, 2)))) == Set((21, 22))
  focus = ClockShift(:mutation; slope=1, people=(1,))
  @test apply_move(rng, focus, pinned.problem, pinned_draw, work) === pinned_draw
  @test work.outcome === :infeasible

  boundary, on_bound = clock_shift_fixture(lower=1.0)
  @test apply_move(rng, move, boundary.problem, on_bound, work) === on_bound
  @test work.outcome === :infeasible

  narrow, with_prior = clock_shift_fixture(prior=Uniform(0.5, 1.5))
  @test apply_move(clock_tape(0.6), move, narrow.problem, with_prior, work) === with_prior
  @test work.outcome === :infeasible

  # A partial translation cannot put a patient's acquisition before the
  # retained source reaches infectious onset or after its own specimen.
  @test apply_move(clock_tape(0.9), move, fit.problem, old, work) === old
  @test work.outcome === :infeasible
  sampled, with_sample = clock_shift_fixture(timed=true)
  @test apply_move(clock_tape(0.6), move, sampled.problem, with_sample, work) === with_sample
  @test work.outcome === :infeasible
end

function compact_clock_fixture()
  return compact_clock_risk((p, pop, i) -> p[1])
end

function compact_clock_risk(external)
  pop = Population(DataFrame(id=1:3))
  initial = [State_I, State_S, State_S]
  seq = Union{Nothing,RNASeq}[nothing, RNASeq("A"), RNASeq("C")]
  obs = EventObservations{SI}([-Inf, 1.75, 2.75], seq)
  unit(p, pop, i) = 1.0
  rf = RiskFunctions{SI}(external, unit, (p, pop, i, j) -> 0.3, unit)
  none = UnivariateDistribution[]
  priors = RiskPriors{SI}(UnivariateDistribution[Uniform(0.1, 0.3)], none, none, none)
  fit = MCMC(obs, EventExtents{SI}(1.0), pop, initial, rf, priors, JC69,
             UnivariateDistribution[Uniform(0.25, 4.0)])
  return fit
end

@testset "One-pass ClockShift with an absolute JC69 rate" begin
  fit = compact_clock_fixture()
  events = Events{SI}([-Inf, 1., 2.])
  h = History(events)
  links = [Transmission(EpisodeID(2, 2), EpisodeID(1, 0)),
           Transmission(EpisodeID(3, 3), EpisodeID(2, 2))]
  network = TransmissionNetwork(h, links)
  risk = RiskParameters{SI}([0.2], Float64[], Float64[], Float64[])
  p = (risk=risk, substitution=JC69(1.0))
  seed = HistoryDraw(events, p, network, HistoryScore(0, 0, 0, 0, 0))
  old = HistoryDraw(events, p, network, replay(fit, seed))
  chain = Pathogen._chain(SI, PhyloILM, old, nothing, nothing)
  move = ClockShift(slope=8log(2), width=0.25)
  schedule = Pathogen._course_schedule(fit, chain, (move,))
  next, terms = Pathogen._apply_course_moves(clock_tape(0.75, 0.; dates=2), chain,
                                             (old, nothing), schedule)
  @test [e.time for e in next.history] == [1.125, 2.125]
  @test next.parameters.risk === old.parameters.risk
  @test next.parameters.substitution.λ == 2.0
  @test next.sources == old.sources && sum(terms) ≈ next.score.source
  @test next.score ≈ replay(fit, next)
  @test_throws ArgumentError Pathogen._course_schedule(fit, chain, (ClockShift(:λ; slope=1),))
end

# Keep risks and dates fixed and force an invalid proposal that has
# positive prior density. The random threshold would otherwise accept it.
struct NegativeClockRNG <: AbstractRNG end
Random.rand(::NegativeClockRNG) = 0.0
Pathogen.generate(::NegativeClockRNG, ::Type{JC69}, old::JC69, cov::Matrix{Float64}) =
  JC69(-0.25; safe=false)
Pathogen._date_order(::NegativeClockRNG, h::Events{SI}, ext::EventExtents{SI}) = Int[]
Pathogen.generate(::NegativeClockRNG, ::Type{RiskParameters{SI}}, old::RiskParameters{SI},
                  cov::Matrix{Float64}) = old

@testset "A prior covering invalid clock rates cannot admit them" begin
  rng = NegativeClockRNG()
  fit = compact_clock_fixture()
  fit.substitution_model_prior[1] = Uniform(-2.,2.)
  @test Pathogen._supported_substitution(JC69())
  @test Pathogen._supported_substitution(K80(0.2,0.4))
  @test !Pathogen._supported_substitution(K80(0.2,0.; safe=false))
  @test Pathogen._supported_substitution(F81(0.25,0.25,0.25,0.25))
  @test !Pathogen._supported_substitution(F81(0.25,0.25,0.25,0.4; safe=false))
  @test Pathogen._substitution(p -> JC69(-1.; safe=false), NamedTuple()) === nothing
  @test Pathogen._substitution(JC69(Inf; safe=false), NamedTuple()) === nothing
  fit.substitution_model_prior[1] = Uniform(-2.,-1.)
  @test Pathogen._initialization_attempt(StableRNG(33),fit,-Inf) === nothing
  fit.substitution_model_prior[1] = Uniform(-2.,2.)
  events = Events{SI}([-Inf,1.,2.])
  net = TransmissionNetwork(History(events),[Transmission(EpisodeID(2,2),EpisodeID(1,0)),
                      Transmission(EpisodeID(3,3),EpisodeID(2,2))])
  p = (risk=RiskParameters{SI}([0.2],Float64[],Float64[],Float64[]), substitution=JC69(1.))
  for base in ("C","A"), power in (0.,0.5,1.), split in (true,false)
    records = deepcopy(fit.event_observations)
    records.seq[3] = RNASeq(base)
    fit = MCMC(fit; event_observations=records)
    score = replay(fit,HistoryDraw(events,p,net,HistoryScore(0,0,0,0,0)))
    bad = (risk=p.risk, substitution=JC69(-0.25; safe=false))
    unsupported = replay(fit,HistoryDraw(events,bad,net,score))
    @test unsupported.prior == -Inf && unsupported.genetic == -Inf
    mc = MarkovChain(StableRNG(332),fit,EpidemicState(events,net,p))
    next, _ = Pathogen._course_transition(rng,mc,fit,ones(1,1),ones(1,1),0.1,GeneticTarget(power);
                         event_batches=0,DA_couple=true,split_parameters=split)
    @test next.parameters.substitution.λ == 1.
    @test next.score ≈ score
  end
end
