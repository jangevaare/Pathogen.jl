@testset "Legacy first-event conditioning and source attribution" for course in (SI, SIR, SEI, SEIR)
  has_latency = course in (SEI, SEIR)
  has_removal = course in (SIR, SEIR)
  population = Population(DataFrame(id=1:3), [0.0 3.0 1.0; 0.0 0.0 2.0; 0.0 0.0 0.0])
  states = [State_I, State_S, State_S]
  infections = [-Inf, has_latency ? 2.0 : 1.0, NaN]
  exposures = [-Inf, 1.0, NaN]
  removals = [3.0, 4.0, NaN]
  initial_rates = (_constant, _one, perf_distance_pair, _one)
  initial_parameters = ([1.0], Float64[], Float64[], Float64[])
  if course == SI
    events = Events{SI}(infections)
    risk_functions = RiskFunctions{SI}(initial_rates...)
    risk_parameters = RiskParameters{SI}(initial_parameters...)
  elseif course == SIR
    events = Events{SIR}(infections, removals)
    risk_functions = RiskFunctions{SIR}(initial_rates..., _constant)
    risk_parameters = RiskParameters{SIR}(initial_parameters..., [0.5])
  elseif course == SEI
    events = Events{SEI}(exposures, infections)
    risk_functions = RiskFunctions{SEI}(initial_rates..., _constant)
    risk_parameters = RiskParameters{SEI}(initial_parameters..., [0.25])
  else
    events = Events{SEIR}(exposures, infections, removals)
    risk_functions = RiskFunctions{SEIR}(initial_rates..., _constant, _constant)
    risk_parameters = RiskParameters{SEIR}(initial_parameters..., [0.25], [0.5])
  end

  # The first finite acquisition competes with the bystander's acquisition
  # and, where applicable, the initially infectious person's removal.
  expected = log(4.0 / (has_removal ? 6.5 : 6.0))
  if has_latency
    expected += log(0.25) - (has_removal ? 2.75 : 2.25)
  end
  if has_removal
    # The bystander remains susceptible and contributes to both integrals.
    expected += log(0.5) - 5.0 * (3.0 - infections[2])
    expected += log(0.5) - 3.5
  end

  score, rates, acquired_ids = Pathogen.loglikelihood(risk_parameters, risk_functions, events,
                                                       population, states)
  @test score ≈ expected
  @test acquired_ids == [2]
  external = TransmissionNetwork(states)
  Pathogen.update!(external, ExogenousTransmission(2))
  internal = TransmissionNetwork(states)
  Pathogen.update!(internal, EndogenousTransmission(2, 1))
  external_terms = Pathogen._network_logprobabilities(external, rates, nothing, acquired_ids, states)
  internal_terms = Pathogen._network_logprobabilities(internal, rates, nothing, acquired_ids, states)
  @test external_terms ≈ [0.0, log(0.25), 0.0]
  @test internal_terms ≈ [0.0, log(0.75), 0.0]
  @test exp(score + sum(external_terms)) + exp(score + sum(internal_terms)) ≈ exp(expected)

  # Use the identical history and hazards on a fixed window. The only
  # changes are restoring the first wait and the survival of the bystander
  # after the final jump. Source probabilities stay conditional on that jump.
  h = History(events, (0.0, 5.0))
  pressure = SourceRates(1.0, population.distances)
  rates = has_latency ? (exposure=pressure, infection=0.25) : (infection=pressure,)
  has_removal && (rates = merge(rates, (removal=0.5,)))
  conventional = EpidemicModel(ILM, h.graph, population, states, h.window, rates)
  joint = EpidemicModel(TNILM, h.graph, population, states, h.window, rates)
  legacy = EpidemicModel(ILM, h.graph, population, states, h.window, rates; conditioning=:legacy)
  @test replay(legacy, h).epidemic ≈ score
  first_total = has_removal ? 6.5 : 6.0
  last_total = has_removal ? 1.0 : 4.0
  adjusted = score + log(first_total) - first_total * first(h).time -
             last_total * (h.window[2] - last(h.events).time)
  @test replay(conventional, h).epidemic ≈ adjusted
  child = EpisodeID(2, first(acquisitions(h)).id)
  for (parent, net, terms) in ((nothing, external, external_terms),
                               (EpisodeID(1, 0), internal, internal_terms))
    links = [Transmission(child, parent)]
    s = replay(joint, h; sources=links)
    @test s.epidemic ≈ adjusted
    @test s.source ≈ sum(terms)
    @test TransmissionNetwork(h, links).internal == net.internal
    @test TransmissionNetwork(h, links).external == net.external
  end
  empty_course = Events{course}(states)
  empty_path = History(empty_course, h.window)
  @test first(Pathogen.loglikelihood(risk_parameters, risk_functions, empty_course,
                                     population, states)) == 0.0
  @test replay(conventional, empty_path).epidemic ≈ -5 * first_total
  @test replay(legacy, empty_path).epidemic == 0.0

  times = collect(0.0:4.0)
  infectious = [1, has_latency ? 1 : 2, 2, has_removal ? 1 : 2, has_removal ? 0 : 2]
  recipe = Pathogen.RecipesBase.apply_recipe
  line = first(recipe(Dict{Symbol, Any}(), events, State_I, times))
  @test line.args == (times, infectious)
  band = Pathogen._epidemic_curve_distribution([events, events], State_I, times)
  points = collect(zip(times, Float64.(infectious)))
  @test band == [points; reverse(points)]
end

@testset "Legacy stored draws and summaries" for course in (SI, SIR, SEI, SEIR), phylo in (false, true)
  simulation, priors, extents, states = rng_fixture(course, phylo)
  simulate!(MersenneTwister(42), simulation; tmax=50.0)
  observations = rng_observe(MersenneTwister(13), simulation)
  fit = rng_mcmc(observations, simulation, priors, extents, states)
  start!(MersenneTwister(77), fit; attempts=20)
  chain = first(fit.markov_chains)
  rng = MersenneTwister(181)
  options = phylo ? (split_parameters=true,) : (condition_on_network=true,)
  iterate!(rng, chain, fit, 2, 0.065; adapt_cov=0, progress=false, options...)
  before = deepcopy(rng_snapshot(chain))
  iterate!(rng, chain, fit, 3, 0.065; adapt_cov=0, progress=false, options...)
  @test chain.iterations == 5
  for (draws, saved) in zip(rng_snapshot(chain)[2:end], before[2:end])
    if saved !== nothing
      @test isequal(draws[1:length(saved)], saved)
    end
  end
  @test all(isfinite, chain.log_posterior)
  @test [sum(replay(fit, chain, k)) for k in eachindex(chain.events)] ≈ chain.log_posterior
  @test chain.log_posterior ≈ [reference_joint_score(chain, fit, i) for i in eachindex(chain.events)]

  # The worker model keeps the full specification while leaving draws on
  # their owning chains.
  worker_fit = Pathogen._model_only(fit)
  @test typeof(worker_fit) == typeof(fit)
  @test worker_fit.starting_states == states
  @test isempty(worker_fit.markov_chains)

  retained = 2:2:6
  risk_draws = convert(Matrix{Float64}, chain.risk_parameters[retained])
  expected = vec(mean(risk_draws; dims=1))
  if phylo
    push!(expected, mean(model.λ for model in chain.substitution_model[retained]))
    tree, leaves = generate(Tree, chain.events[end], observations.infection, chain.transmission_network[end])
    @test tree isa Tree
    @test [i for i in eachindex(leaves) if leaves[i] !== nothing] ==
          findall(t -> !isnan(t), observations.infection)
  end
  @test summary(fit; burnin=1, thin=2).mean ≈ expected
  posterior = TransmissionNetworkPosterior(chain; burnin=1, thin=2)
  networks = chain.transmission_network[retained]
  @test posterior.external ≈ mean(network.external for network in networks)
  @test posterior.internal ≈ mean(network.internal for network in networks)
end

@testset "Initially exposed people retain their initial stage" for course in (SEI, SEIR),
    model in (TNILM, ILM, PhyloILM)
  simulation, priors, _, _ = rng_fixture(course, model == PhyloILM)
  initial = [State_E, State_E, State_S, State_S, State_S]
  onset = [1.5, NaN, 4.0, NaN, NaN]
  removed = [5.0, NaN, NaN, NaN, NaN]
  distinct_reports = Union{Nothing,RNASeq}[RNASeq("AC"), nothing, RNASeq("AG"), nothing, nothing]
  if course == SEIR
    extents = EventExtents{SEIR}((0.1, 0.3), (0.1, 0.4), 0.5)
    observations = model == PhyloILM ? EventObservations{SEIR}(onset, removed, distinct_reports) :
                                      EventObservations{SEIR}(model, onset, removed)
  else
    extents = EventExtents{SEI}((0.1, 0.3), (0.1, 0.4))
    observations = model == PhyloILM ? EventObservations{SEI}(onset, distinct_reports) :
                                      EventObservations{SEI}(model, onset)
  end
  fit = rng_mcmc(observations, simulation, priors, extents, initial)
  rng = MersenneTwister(28)
  start!(rng, fit; attempts=3)
  chain = first(fit.markov_chains)
  first_draw = first(chain.events)
  expected_bounds = (onset[1] - 0.4, onset[1] - 0.1)
  @test Pathogen._bounds(1, State_I, extents, observations, first_draw) == expected_bounds
  if model != ILM
    network = first(chain.transmission_network)
    @test Pathogen._bounds(1, State_I, extents, observations, first_draw, network) == expected_bounds
    @test network.external[1:2] == [true, true]
    @test network.internal[1, 3]
  end
  options = model == TNILM ? (condition_on_network=true,) :
            model == PhyloILM ? (split_parameters=true,) : NamedTuple()
  iterate!(rng, fit, 3, 0.08; adapt_cov=0, event_batches=2, progress=false, options...)
  for (k, draw) in enumerate(chain.events)
    @test draw.exposure[1:2] == [-Inf, -Inf]
    @test expected_bounds[1] <= draw.infection[1] <= expected_bounds[2]
    @test isnan(draw.infection[2])
    @test state_at(draw, 1, 0.0) == State_E
    @test state_at(draw, 2, 0.0) == state_at(draw, 2, 7.0) == State_E
    score = replay(fit, chain, k)
    @test score.observation == score.source == 0.0
    @test sum(score) ≈ chain.log_posterior[k]
  end
  converted = History(last(chain.events), (0.0, 7.0))
  @test converted.initial == initial
  @test [event.individual for event in acquisitions(converted)] == [3]
  @test isequal(convert(Matrix{Float64}, Events{course}(converted)),
                convert(Matrix{Float64}, last(chain.events)))

  bad_draw = copy(first_draw)
  bad_draw.exposure[1] = NaN
  @test Pathogen._course_observation_score(fit, bad_draw) == -Inf
  bad_draw = copy(first_draw)
  bad_draw.exposure[3] = -Inf
  @test Pathogen._course_observation_score(fit, bad_draw) == -Inf
end

@testset "Initial infectious and removed states with missing reports" for course in (SIR, SEIR)
  simulation, priors, _, _ = rng_fixture(course, false)
  initial = [State_I, State_I, State_R, State_R, State_S]
  onset = [-Inf, NaN, NaN, -Inf, NaN]
  removed = [5.0, 6.0, NaN, -Inf, NaN]
  observations = EventObservations{course}(onset, removed)
  extents = course == SEIR ? EventExtents{SEIR}(0.5, 0.5, 1.0) : EventExtents{SIR}(0.5, 1.0)
  fit = rng_mcmc(observations, simulation, priors, extents, initial)
  rng = MersenneTwister(32)
  start!(rng, fit; attempts=2)
  chain = first(fit.markov_chains)
  draw = first(chain.events)
  @test draw.infection[1:4] == fill(-Inf, 4)
  @test 4.0 <= draw.removal[1] <= 5.0
  @test 5.0 <= draw.removal[2] <= 6.0
  @test draw.removal[3:4] == [-Inf, -Inf]
  @test History(draw, (0.0, 7.0)).initial == initial
  @test replay(fit, chain, 1).observation == 0.0
  @test sum(replay(fit, chain, 1)) ≈ chain.log_posterior[1]
  onset[5] = -Inf
  @test_throws ArgumentError generate(rng, Events, fit)
end

@testset "Initial event sentinels must form a course prefix" begin
  @test_throws ArgumentError History(Events{SEI}([NaN], [-Inf]), (0.0, 3.0))
  @test_throws ArgumentError History(Events{SEIR}([-Inf], [NaN], [-Inf]), (0.0, 3.0))
  @test_throws ArgumentError History(Events{SIR}([1.0], [-Inf]), (0.0, 3.0))
end
