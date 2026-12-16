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

  score, rates, acquisitions = Pathogen.loglikelihood(risk_parameters, risk_functions, events,
                                                       population, states)
  @test score ≈ expected
  @test acquisitions == [2]
  external = TransmissionNetwork(states)
  Pathogen.update!(external, ExogenousTransmission(2))
  internal = TransmissionNetwork(states)
  Pathogen.update!(internal, EndogenousTransmission(2, 1))
  external_terms = Pathogen._network_logprobabilities(external, rates, nothing, acquisitions, states)
  internal_terms = Pathogen._network_logprobabilities(internal, rates, nothing, acquisitions, states)
  @test external_terms ≈ [0.0, log(0.25), 0.0]
  @test internal_terms ≈ [0.0, log(0.75), 0.0]
  @test exp(score + sum(external_terms)) + exp(score + sum(internal_terms)) ≈ exp(expected)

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
