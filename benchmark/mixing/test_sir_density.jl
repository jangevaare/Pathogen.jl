using ForwardDiff: gradient
using Random: MersenneTwister, rand
using Test

isdefined(@__MODULE__, :SIRRiskDensity) || include("sir_density.jl")

function _sir_reference_parameters(x)
    sparks = length(x) == 3 ? x[1:1] : Float64[]
    return RiskParameters{SIR}(sparks, Float64[], x[end - 1:end - 1], Float64[], x[end:end])
end

function _sir_replay_target(mcmc, events, network, x, workspace)
    parameters = _sir_reference_parameters(x)
    prior = Pathogen.logprior(parameters, mcmc.risk_priors)
    isfinite(prior) || return -Inf
    likelihood, rates, transmissions = Pathogen.loglikelihood(parameters, mcmc.risk_functions,
        events, mcmc.population, mcmc.starting_states; workspace)
    isfinite(likelihood) || return -Inf
    network_terms = Pathogen._network_logprobabilities(network, rates,
        mcmc.transmission_network_prior, transmissions, mcmc.starting_states)
    return likelihood + prior + sum(network_terms)
end

function _sir_central_gradient(logdensity, x)
    return map(eachindex(x)) do i
        step = 0.00002 * abs(x[i])
        lower, upper = copy(x), copy(x)
        lower[i] -= step
        upper[i] += step
        (logdensity(upper) - logdensity(lower)) / (2 * step)
    end
end

function _sir_check_gradient(target, replay, x)
    score, analytic = LogDensityProblems.logdensity_and_gradient(target, x)
    autodiff = gradient(p -> LogDensityProblems.logdensity(target, p), x)
    numerical = _sir_central_gradient(replay, x)
    @test score == LogDensityProblems.logdensity(target, x)
    # Replaying incremental hazard updates can accumulate rounding differences.
    @test isapprox(score, replay(x); atol=1e-8, rtol=2e-12)
    @test all(isapprox.(analytic, autodiff; atol=3e-10, rtol=3e-12))
    @test all(isapprox.(analytic, numerical; atol=4e-5, rtol=2e-5))
end

function _sir_fixture_check(mcmc, events, network, points)
    workspace = Pathogen.LikelihoodWorkspace(SIR, length(events.infection))
    target = SIRRiskDensity(mcmc, events, network; condition_on_network=true)
    replay(x) = _sir_replay_target(mcmc, events, network, x, workspace)
    @test LogDensityProblems.dimension(target) == length(first(points))
    @test LogDensityProblems.capabilities(target) isa LogDensityProblems.LogDensityOrder{1}
    for x in points
        @test isfinite(replay(x))
        _sir_check_gradient(target, replay, x)
    end
    x = copy(first(points))
    x[end] = -0.01
    @test replay(x) == LogDensityProblems.logdensity(target, x) == -Inf
    x = copy(first(points))
    x[end - 1] = 7.01
    @test replay(x) == LogDensityProblems.logdensity(target, x) == -Inf
    x[end - 1] = Inf
    @test LogDensityProblems.logdensity(target, x) == -Inf
    @test first(LogDensityProblems.logdensity_and_gradient(target, x)) == -Inf
    if length(x) == 3
        x = copy(first(points))
        x[1] = -0.01
        @test replay(x) == LogDensityProblems.logdensity(target, x) == -Inf
    end
    return target
end

function _sir_tiny_fixture(rng, states; sparks_active, sparks_prior)
    n = length(states)
    distances = 0.35 .+ 3 .* rand(rng, n, n)
    for i in 1:n
        distances[i, i] = 0.0
    end
    # Asymmetric distances catch confusing the source and recipient indices.
    population = Population(DataFrame(riskfactor1=0.1 .+ 2 .* rand(rng, n)), distances)
    functions = RiskFunctions{SIR}(sparks_active ? _sir_sparks : _sir_no_sparks,
                                   _sir_one, _sir_distance, _sir_one, _sir_removal)
    priors = RiskPriors{SIR}(sparks_prior ? UnivariateDistribution[Exponential(0.3)] : UnivariateDistribution[],
                            UnivariateDistribution[], [Uniform(1.0, 7.0)],
                            UnivariateDistribution[], [Uniform(0.0, 1.0)])
    observations = EventObservations{SIR}(fill(NaN, n), fill(NaN, n))
    return MCMC(observations, EventExtents{SIR}(5.0, 5.0), population, states, functions, priors)
end

function _sir_point(rng, mcmc)
    x = [1.2 + 5.6 * rand(rng), 0.05 + 0.9 * rand(rng)]
    if !isempty(mcmc.risk_priors.sparks)
        pushfirst!(x, mean(only(mcmc.risk_priors.sparks)) * (0.1 + 3 * rand(rng)))
    end
    return x
end

@testset "Conditional SIR risk density" begin
    rng = MersenneTwister(19_812)
    @testset "First event and omitted follow-up" begin
        states = [State_I, State_S]
        mcmc = _sir_tiny_fixture(rng, states; sparks_active=true, sparks_prior=true)
        events = Events{SIR}([-Inf, NaN], [23.0, NaN])
        network = TransmissionNetwork(states)
        x = [0.25, 2.0, 0.3]
        target = _sir_fixture_check(mcmc, events, network, [x])
        removal_rate = x[3] * mcmc.population.risks[1, :riskfactor1]
        exposure_rate = mcmc.population.distances[1, 2]^(-x[2]) + x[1]
        prior = Pathogen.logprior(_sir_reference_parameters(x), mcmc.risk_priors)
        @test LogDensityProblems.logdensity(target, x) ≈ prior + log(removal_rate / (removal_rate + exposure_rate))
        shifted = Events{SIR}([-Inf, NaN], [-33.0, NaN])
        shifted_target = SIRRiskDensity(mcmc, shifted, network; condition_on_network=true)
        @test LogDensityProblems.logdensity(shifted_target, x) == LogDensityProblems.logdensity(target, x)
        empty_events = Events{SIR}(states)
        no_events = _sir_fixture_check(mcmc, empty_events, network, [x])
        @test LogDensityProblems.logdensity(no_events, x) ≈ prior
        @test_throws ArgumentError SIRRiskDensity(mcmc, events, network; condition_on_network=false)
        @test_throws DimensionMismatch LogDensityProblems.logdensity(target, [0.4, 0.8])
        @test_throws DimensionMismatch SIRRiskDensity(mcmc, events, TransmissionNetwork(3);
                                                       condition_on_network=true)
        mcmc.transmission_network_prior = TNPrior(ones(2), ones(2, 2))
        @test_throws ArgumentError SIRRiskDensity(mcmc, events, network; condition_on_network=true)
        mcmc.transmission_network_prior = nothing
        invalid_history = Events{SIR}([-Inf, NaN], [23.0, 1.0])
        @test_throws ArgumentError SIRRiskDensity(mcmc, invalid_history, network;
                                                    condition_on_network=true)

        mcmc.population.risks[1, :riskfactor1] = 0.0
        zero_rate = SIRRiskDensity(mcmc, events, network; condition_on_network=true)
        @test LogDensityProblems.logdensity(zero_rate, x) == -Inf
        @test isfinite(LogDensityProblems.logdensity(target, x))
        @test LogDensityProblems.logdensity(target, [0.0, x[2], x[3]]) ≈
            prior + x[1] / mean(only(mcmc.risk_priors.sparks)) +
            log(removal_rate / (removal_rate + exposure_rate - x[1]))
        @test LogDensityProblems.logdensity(target, [x[1], x[2], 0.0]) == -Inf

        susceptible = fill(State_S, 2)
        mcmc = _sir_tiny_fixture(rng, susceptible; sparks_active=true, sparks_prior=true)
        events = Events{SIR}([4.0, NaN], [NaN, NaN])
        network = TransmissionNetwork([true, false], falses(2, 2))
        zero_removal = [x[1], x[2], 0.0]
        prior = Pathogen.logprior(_sir_reference_parameters(zero_removal), mcmc.risk_priors)
        target = SIRRiskDensity(mcmc, events, network; condition_on_network=true)
        @test LogDensityProblems.logdensity(target, zero_removal) ≈ prior - log(2)
        @test LogDensityProblems.logdensity(target, [0.0, x[2], 0.0]) == -Inf
    end

    @testset "Ties, censoring and refreshed network" begin
        states = [State_I, State_S, State_S, State_R, State_S, State_S]
        mcmc = _sir_tiny_fixture(rng, states; sparks_active=true, sparks_prior=true)
        events = Events{SIR}([-Inf, 0.25, 0.25, -Inf, 2.0, NaN],
                            [0.25, 1.5, NaN, -Inf, NaN, NaN])
        internal = falses(6, 6)
        internal[1, 2] = internal[2, 3] = true
        external = [true, false, false, true, true, false]
        network = TransmissionNetwork(external, internal)
        points = [_sir_point(rng, mcmc) for _ in 1:8]
        original = _sir_fixture_check(mcmc, events, network, points)
        x = first(points)
        value = LogDensityProblems.logdensity(original, x)

        internal[2, 3] = false
        internal[1, 3] = true
        changed_network = TransmissionNetwork(external, internal)
        network_update = _sir_fixture_check(mcmc, events, changed_network, points)
        @test LogDensityProblems.logdensity(network_update, x) != value

        events.infection[2] = 0.125
        history_update = _sir_fixture_check(mcmc, events, changed_network, points)
        @test LogDensityProblems.logdensity(history_update, x) != LogDensityProblems.logdensity(network_update, x)
        @test LogDensityProblems.logdensity(original, x) == value
        internal[1, 2] = false
        internal[3, 2] = true  # This parent's infection is too late.
        bad_network = TransmissionNetwork(external, internal)
        target = SIRRiskDensity(mcmc, events, bad_network; condition_on_network=true)
        workspace = Pathogen.LikelihoodWorkspace(SIR, 6)
        @test _sir_replay_target(mcmc, events, bad_network, x, workspace) ==
            LogDensityProblems.logdensity(target, x) == -Inf
    end

    @testset "Randomized small epidemics" begin
        for scenario in (:spark, :no_spark, :prior_only), _ in 1:32
            states = rand(rng, [State_S, State_S, State_I, State_R], rand(rng, 2:10))
            mcmc = _sir_tiny_fixture(rng, states; sparks_active=scenario == :spark,
                                    sparks_prior=scenario != :no_spark)
            simulation = Simulation(mcmc.population, states, mcmc.risk_functions,
                                    _sir_reference_parameters(_sir_point(rng, mcmc)))
            simulate!(rng, simulation; tmax=0.1 + 3 * rand(rng))
            _sir_fixture_check(mcmc, simulation.events, simulation.transmission_network,
                               [_sir_point(rng, mcmc) for _ in 1:6])
        end
    end

    @testset "Notebook-sized histories" begin
        for model in (:tn, :phylo, :phylo_ascertained)
            fixture = sir_fixture(model)
            simulation = fixture.simulation
            _sir_fixture_check(fixture.mcmc, simulation.events, simulation.transmission_network,
                               [_sir_point(rng, fixture.mcmc) for _ in 1:10])

            initial = sir_start(fixture; attempts=500)
            mcmc = initial.mcmc
            if model == :tn
                iterate!(initial.rng, mcmc, 4, 0.25; condition_on_network=true,
                         event_batches=20, adapt_cov=0, progress=false)
            else
                iterate!(initial.rng, mcmc, 4, 0.25; event_batches=20, adapt_cov=0, progress=false)
            end
            chain = only(mcmc.markov_chains)
            for (events, network) in zip(chain.events, chain.transmission_network)
                _sir_fixture_check(mcmc, events, network, [_sir_point(rng, mcmc) for _ in 1:8])
            end
        end
    end
end
