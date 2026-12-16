using Test
using LinearAlgebra: logabsdet

isdefined(@__MODULE__, :field_fixture) || include("field.jl")

@testset "Original field inputs" begin
    hagelloch = field_fixture(:hagelloch)
    h = hagelloch.mcmc
    @test h isa MCMC{SEIR, TNILM}
    @test size(h.population.risks, 1) == 188
    @test all(==(State_S), h.starting_states)
    @test h.event_observations.infection[1] == 22.0
    @test h.event_observations.removal[1] == 30.0
    @test h.event_extents.exposure == (5.0, 14.0)
    @test h.event_extents.infection == (0.0, 3.0)
    @test h.event_extents.removal == (0.0, 2.0)
    @test h.population.distances[2, 1] == (Inf, true, true)
    @test isapprox(hagelloch.d0, 109.34463864314519; rtol=1e-12)
    @test h.transmission_network_prior === nothing
    @test [maximum(h.risk_priors[i]) for i in 1:7] == [0.1, 7, 7, 1, 1, 1, 1]
    @test hagelloch.seeds == (4321, 4322, 4323, 4324)
    @test hagelloch.event_times.σ == 1.0
    @test hagelloch.event_times.batches == 10
    @test hagelloch.condition_on_network

    tomato = field_fixture(:tomato)
    t = tomato.mcmc
    @test t isa MCMC{SI, TNILM}
    @test t.population.risks.id == collect(1:520)
    @test count(==(State_I), t.starting_states) == 13
    @test count(==(-Inf), t.event_observations.infection) == 13
    @test count(isfinite, t.event_observations.infection) == 314
    @test t.event_extents.infection == (0.0, 14.0)
    @test t.population.distances[2, 1] == 1.0
    @test length(t.risk_priors) == 2
    @test params(t.risk_priors[1]) == (1.0, 0.5)
    @test params(t.risk_priors[2]) == (1.0, 1.0)
    @test tomato.seeds == (5432, 5433, 5434, 5435)
    @test tomato.event_times.σ == 2.0
    @test tomato.event_times.batches == 20
    @test !tomato.condition_on_network
    @test_throws ArgumentError field_sampler(tomato, :reference_distance)
end

@testset "Hagelloch distance coordinates" begin
    fixture = field_fixture(:hagelloch)
    priors = fixture.mcmc.risk_priors
    current = [0.004, 2.8, 4.1, 0.03, 0.3, 0.11, 0.39]
    for (variant, log_d0) in ((:reference_distance, log(fixture.d0)), (:plain_log, 0.0))
        update = field_sampler(fixture, variant).risk_parameters
        z = _hagelloch_link(update, priors, current)
        @test z[2] ≈ log(current[2]) - current[3] * log_d0
        natural, logjac = _hagelloch_unlink(update, priors, z)
        @test natural ≈ current

        h = 1e-5
        columns = map(eachindex(z)) do j
            delta = zeros(length(z))
            delta[j] = h
            upper = first(_hagelloch_unlink(update, priors, z + delta))
            lower = first(_hagelloch_unlink(update, priors, z - delta))
            (upper - lower) / (2h)
        end
        jac = hcat(columns...)
        logabs, sign = logabsdet(jac)
        @test sign == 1
        @test logabs ≈ logjac atol=1e-8
        @test jac[2, 2] ≈ current[2] atol=1e-8
        @test jac[3, 2] == 0.0
        β_derivative = current[3] * (7.0 - current[3]) / 7.0
        @test jac[2, 3] ≈ current[2] * β_derivative * log_d0 atol=1e-8 rtol=2e-9
        distance = fixture.mcmc.population.distances[1, 4][1]
        @test exp(z[2]) * (distance / exp(log_d0))^(-current[3]) ≈ current[2] * distance^(-current[3])

        evaluations = Ref(0)
        target = ParameterTarget(priors) do x
            evaluations[] += 1
            @test all(i -> minimum(priors[i]) < x[i] < maximum(priors[i]), eachindex(x))
            return -sum(abs2, x)
        end
        # A large move on log κ1 or on the linked β falls outside the
        # original natural support, including numerically rounded endpoints.
        for i in (2, 3)
            scales = fill(1e-2, 7)
            scales[i] = 1e6
            result = parameter_step(MersenneTwister(48), update, target, current, nothing;
                                    covariance=_field_covariance(scales, 7),
                                    iteration=1, adapt_until=0)
            @test result.parameters === current
            @test !result.accepted
            @test result.info.support_failure
        end
        @test evaluations[] == 2
    end
end

function _check_field_score(m, expected_sweeps, event_batches)
    c = only(m.markov_chains)
    @test length(c) == expected_sweeps
    @test all(isfinite, c.log_posterior)
    @test all(s -> s.risk.proposals == 1 && s.network.draws == 1, c.statistics)
    @test all(s -> s.events.proposals == event_batches, c.statistics)
    risk = c.risk_parameters[end]
    likelihood, rates, ids = Pathogen.loglikelihood(risk, m.risk_functions, c.events[end],
                                                   m.population, m.starting_states)
    terms = Pathogen._network_logprobabilities(c.transmission_network[end], rates,
                                              m.transmission_network_prior, ids, m.starting_states)
    @test c.log_posterior[end] ≈ likelihood + Pathogen.logprior(risk, m.risk_priors) + sum(terms)
end

@testset "Paired field sweeps" begin
    hagelloch = field_fixture(:hagelloch)
    initialized = field_start(hagelloch; attempts=16)
    rng_first = rand(copy(initialized.rng))
    events = BatchedEventMoves(1.0; batches=1)
    centered = field_sampler(hagelloch, :reference_distance; proposal_sd=1e-5, event_times=events)
    control = field_sampler(hagelloch, :plain_log; proposal_sd=1e-5, event_times=events)
    adapted = field_run(initialized, centered, 1; warmup=2, adapt_cov=1)
    fixed = field_run(initialized, control, 1; adapt_cov=0)
    _check_field_score(adapted.mcmc, 3, 1)
    _check_field_score(fixed.mcmc, 1, 1)

    initial_chain = only(initialized.mcmc.markov_chains)
    @test length(initial_chain) == 0
    @test rand(copy(initialized.rng)) == rng_first
    ada = only(adapted.mcmc.markov_chains)
    fix = only(fixed.mcmc.markov_chains)
    @test convert(Vector{Float64}, ada.risk_parameters[1]) ==
          convert(Vector{Float64}, fix.risk_parameters[1]) ==
          convert(Vector{Float64}, initial_chain.risk_parameters[1])
    @test ada.transmission_network[1].internal == fix.transmission_network[1].internal
    @test ada.events[1].exposure == fix.events[1].exposure
    @test Pathogen.OnlineStats.nobs(ada.Σrp) == 2
    @test Pathogen.OnlineStats.nobs(fix.Σrp) == 0

    tomato = field_fixture(:tomato)
    initial_tomato = field_start(tomato; attempts=16)
    sampler = field_sampler(tomato, :transformed; proposal_sd=1e-5,
                            event_times=BatchedEventMoves(2.0; batches=1))
    run = field_run(initial_tomato, sampler, 1; adapt_cov=0)
    _check_field_score(run.mcmc, 1, 1)
end
