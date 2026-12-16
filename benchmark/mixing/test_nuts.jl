using ForwardDiff: gradient
using Statistics: mean
using Test

isdefined(@__MODULE__, :ConditionalNUTS) || include("nuts.jl")

function _nuts_fixture(; sparks_active=false, sparks_prior=sparks_active)
    states = [State_I, State_S]
    population = Population(DataFrame(riskfactor1=[1.5, 0.6]), [0.0 1.7; 1.7 0.0])
    functions = RiskFunctions{SIR}(sparks_active ? _sir_sparks : _sir_no_sparks,
                                   _sir_one, _sir_distance, _sir_one, _sir_removal)
    priors = RiskPriors{SIR}(sparks_prior ? [Exponential(0.3)] : UnivariateDistribution[],
                            UnivariateDistribution[], [Uniform(1.0, 7.0)],
                            UnivariateDistribution[], [Uniform(0.0, 1.0)])
    observations = EventObservations{SIR}(fill(NaN, 2), fill(NaN, 2))
    mcmc = MCMC(observations, EventExtents{SIR}(5.0, 5.0), population, states, functions, priors)
    events = Events{SIR}([-Inf, 1.0], [3.0, 4.0])
    network = TransmissionNetwork([true, false], Bool[0 1; 0 0])
    return (; mcmc, events, network, priors)
end

function _nuts_target(fixture; events=fixture.events, network=fixture.network)
    density = SIRRiskDensity(fixture.mcmc, events, network; condition_on_network=true)
    return Pathogen.ParameterTarget(SIRScore(density), fixture.priors)
end

function _nuts_centered_difference(f, z)
    return map(eachindex(z)) do i
        step = 1e-5
        lower, upper = copy(z), copy(z)
        lower[i] -= step
        upper[i] += step
        (f(upper) - f(lower)) / (2step)
    end
end

function _nuts_run(rng, update, target, current, state, iterations, adapt_until)
    return map(iterations) do iteration
        result = Pathogen.parameter_step(rng, update, target, current, state;
                                         covariance=nothing, iteration, adapt_until)
        current, state = result.parameters, result.state
        (; parameters=current, info=result.info, step_size=state.step_size, state)
    end
end

@testset "Optional conditional NUTS" begin
    @testset "Transformed density, gradients and support" begin
        for configuration in ((false, false), (true, true), (false, true))
            sparks_active, sparks_prior = configuration
            fixture = _nuts_fixture(; sparks_active, sparks_prior)
            target = _nuts_target(fixture)
            problem = _NUTSLogDensity(target)
            score(z) = LogDensityProblems.logdensity(problem, z)
            d = length(target)
            @test LogDensityProblems.dimension(problem) == d
            @test LogDensityProblems.capabilities(problem) isa LogDensityProblems.LogDensityOrder{1}
            for z in (zeros(d), collect(range(-2.4, 0.7; length=d)),
                      collect(range(1.2, -0.9; length=d)))
                value, analytic = LogDensityProblems.logdensity_and_gradient(problem, z)
                x, logjac = Pathogen._unlink_parameters(target.priors, z)
                @test value == score(z) == target(x) + logjac
                @test Pathogen._link_parameters(target.priors, x) ≈ z atol=1e-12
                @test analytic ≈ gradient(score, z) atol=1e-10
                @test analytic ≈ _nuts_centered_difference(score, z) atol=1e-8
            end
            @test problem.gradient_calls == 3
            @test !problem.support_failure
            for tail in (-1e3, 1e3, Inf, NaN)
                z = fill(tail, d)
                @test score(z) == -Inf
                value, analytic = LogDensityProblems.logdensity_and_gradient(problem, z)
                @test value == -Inf
                @test analytic == zeros(d)
            end
            @test problem.gradient_calls == 7
            @test problem.support_failure
        end
        target = _nuts_target(_nuts_fixture())
        @test_throws ArgumentError _NUTSLogDensity(
            Pathogen.ParameterTarget(target.logdensity, [Uniform(1.0, 8.0), Uniform(0.0, 1.0)]))
        @test_throws ArgumentError Pathogen.parameter_step(
            MersenneTwister(1), ConditionalNUTS(), target, [1.0, 0.0], nothing;
            covariance=nothing, iteration=1, adapt_until=0)
        for options in ((; step_size=NaN), (; target_acceptance=1.0), (; max_depth=0))
            @test_throws ArgumentError ConditionalNUTS(; options...)
        end
    end

    @testset "Resumption and fresh conditionals" begin
        fixture = _nuts_fixture(; sparks_active=true)
        target = _nuts_target(fixture)
        update = ConditionalNUTS()
        adapt_until = 25
        x = [0.17, 3.0, 0.4]
        whole = _nuts_run(MersenneTwister(277), update, target, x, nothing, 1:40, adapt_until)
        rng = MersenneTwister(277)
        first_chunk = _nuts_run(rng, update, target, x, nothing, 1:12, adapt_until)
        checkpoint = last(first_chunk)
        second_chunk = _nuts_run(copy(rng), update, target, checkpoint.parameters,
                                 deepcopy(checkpoint.state), 13:40, adapt_until)
        resumed = vcat(first_chunk, second_chunk)
        for (full, split) in zip(whole, resumed)
            @test full.parameters == split.parameters
            @test full.info == split.info
            @test full.step_size == split.step_size
            @test full.info.gradient_calls == full.info.n_steps + 1
            @test 0 <= full.info.tree_depth <= update.max_depth
            @test 0 <= full.info.acceptance_rate <= 1
        end
        @test whole[adapt_until].info.is_adapt
        @test length(unique(r.info.step_size for r in whole[1:adapt_until])) > 1
        @test all(!r.info.is_adapt && r.info.step_size == whole[adapt_until].step_size
                  for r in whole[(adapt_until + 1):end])
        @test x == [0.17, 3.0, 0.4]
        shortened = _nuts_run(copy(rng), update, target, checkpoint.parameters,
                              deepcopy(checkpoint.state), 13:16, 12)
        through_short_warmup = _nuts_run(MersenneTwister(277), update, target, x, nothing, 1:16, 12)
        @test [r.info for r in shortened] == [r.info for r in through_short_warmup[13:16]]
        @test [r.parameters for r in shortened] == [r.parameters for r in through_short_warmup[13:16]]

        divergent = Pathogen.parameter_step(MersenneTwister(515), ConditionalNUTS(step_size=1e8),
            target, x, nothing; covariance=nothing, iteration=1, adapt_until=0)
        @test divergent.info.divergence
        @test divergent.info.support_failure
        @test divergent.info.gradient_calls == divergent.info.n_steps + 1 == 2
        @test divergent.info.acceptance_rate == 0
        @test divergent.parameters == x

        changed_events = Events{SIR}([-Inf, 1.0], [4.0, 7.0])
        changed_network = TransmissionNetwork([true, true], falses(2, 2))
        final = last(resumed)
        current, state = final.parameters, final.state
        fixed = ConditionalNUTS(step_size=state.step_size)
        for changed in (_nuts_target(fixture; events=changed_events),
                        _nuts_target(fixture; network=changed_network))
            @test changed(current) != target(current)
            held = _nuts_run(MersenneTwister(321), update, changed, current, state, 41:44, adapt_until)
            fresh = _nuts_run(MersenneTwister(321), fixed, changed, current, nothing, 41:44, 0)
            old = _nuts_run(MersenneTwister(321), update, target, current, state, 41:44, adapt_until)
            @test [r.parameters for r in held] == [r.parameters for r in fresh]
            @test [r.info for r in held] == [r.info for r in fresh]
            @test [r.parameters for r in held] != [r.parameters for r in old]
        end
    end

    @testset "Warmup adapts and then freezes a diagonal metric" begin
        target = _nuts_target(_nuts_fixture())
        update = ConditionalNUTS(diagonal=true)
        x = [3.0, 0.4]
        runs = _nuts_run(MersenneTwister(922), update, target, x, nothing, 1:310, 250)
        rng = MersenneTwister(922)
        prefix = _nuts_run(rng, update, target, x, nothing, 1:113, 250)
        point = last(prefix)
        suffix = _nuts_run(rng, update, target, point.parameters, deepcopy(point.state), 114:310, 250)
        @test [r.parameters for r in runs] == [r.parameters for r in vcat(prefix, suffix)]
        @test [r.info for r in runs] == [r.info for r in vcat(prefix, suffix)]
        @test all(r -> r.state.inverse_mass == ones(2), runs[1:99])
        final = runs[250].state
        @test final.inverse_mass != ones(2)
        @test all(x -> isfinite(x) && x > 0, final.inverse_mass)
        @test all(r -> r.state.inverse_mass == final.inverse_mass &&
                  r.info.step_size == final.step_size && r.state.adaptor === nothing, runs[251:end])
        @test_throws ArgumentError _nuts_run(MersenneTwister(1), update, target, x,
                                             nothing, 1:1, typemax(Int))
    end

    @testset "Posterior moments from a two-person epidemic" for diagonal in (false,true)
        target = _nuts_target(_nuts_fixture())
        # Day 1 infection competes with removal of the initial case. Then
        # each infected person contributes one removal rate and a survival
        # factor from day 1 to their respective removals on day 3 and day 4.
        function reference_weight(decay, removal)
            infection = 1.7^(-decay)
            return infection / (infection + 1.5removal) * 0.9removal^2 * exp(-4.8removal)
        end
        @test target([3.0, 0.4]) ≈ log(reference_weight(3.0, 0.4) / 6)
        decay_grid = range(1.03, 6.97; length=100)
        removal_grid = range(0.005, 0.995; length=100)
        weights = [reference_weight(decay, removal) for decay in decay_grid, removal in removal_grid]
        normalizer = sum(weights)
        mean_decay = sum(decay_grid .* weights) / normalizer
        mean_removal = sum(weights .* transpose(removal_grid)) / normalizer
        mean_product = sum(decay_grid .* weights .* transpose(removal_grid)) / normalizer

        warmup = 250
        results = _nuts_run(MersenneTwister(22_705), ConditionalNUTS(; diagonal), target,
                           [3.0, 0.4], nothing, 1:3250, warmup)
        draws = [r.parameters for r in results[(warmup + 1):end]]
        @test all(x -> 1 < x[1] < 7 && 0 < x[2] < 1, draws)
        @test mean(x -> x[1], draws) ≈ mean_decay atol=0.15
        @test mean(x -> x[2], draws) ≈ mean_removal atol=0.025
        @test mean(x -> prod(x), draws) ≈ mean_product atol=0.11
    end
end
