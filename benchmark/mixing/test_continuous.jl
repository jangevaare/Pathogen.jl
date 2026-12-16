using Test
isdefined(@__MODULE__, :SIRRiskUpdate) || include("continuous.jl")

@testset "Four kernels on the same SIR risk target" begin
    f = sir_fixture(:tn)
    conditional = fixed_target(f)
    a = fixed_state(f, AdaptiveMH(), 1)
    b = fixed_state(f, AdaptiveMH(), 1, 12235)
    @test a.x == b.x && a.t(a.x) == b.t(b.x)
    @test rand(a.rng, UInt64, 8) != rand(b.rng, UInt64, 8)
    @test_throws ArgumentError fixed_suite("", 100; seeds=fill(12235, 4))
    for x in CONDITIONAL_STARTS
        @test conditional(x) ≈ first(replay_and_initial_rate(f, x)) atol=1e-7
    end
    # The cubature uses only full replay on one-dimensional sections and
    # restores the nonseparable first-event denominator inside the integral.
    coarse, fine = conditional_reference(f, 128), conditional_reference(f, 256)
    for i in 1:3
        @test isapprox(coarse[i].mean, fine[i].mean; rtol=1e-4)
        @test isapprox(coarse[i].sd, fine[i].sd; rtol=1e-3)
    end

    p = sir_start(f, 11235; attempts=100)
    for name in (RISK_METHODS..., "nuts_diag", "nuts_diag90")
        method = risk_method(name)
        @test preflight_sweeps(method) == preflight_sweeps(SIRRiskUpdate(method)) ==
              (name in ("nuts_diag","nuts_diag90") ? 200 : 100)
        pilot = fixed_chain(f, method, 1, 20, 10, 5)
        @test all(isfinite, pilot.draws)
        @test all(t -> t.target_calls >= 1, pilot.info)
        @test [t.sweep for t in pilot.times] == [5,10,15,20]

        function simulate_blocks(parts)
            m, rng = deepcopy(p.mcmc), copy(p.rng)
            sampler = EpidemicSampler(risk_parameters=SIRRiskUpdate(method),
                event_times=SIRTimeGibbs(link_rate=1.0, reversals=name == "nuts_diag90" ? 100 : 0))
            for n in parts
                iterate!(rng, m, n, sampler; adapt_cov=5, adapt_until=8, progress=false)
            end
            return only(m.markov_chains)
        end
        mc, resumed = simulate_blocks((20,)), simulate_blocks((6,8,6))
        @test mc.log_posterior == resumed.log_posterior
        @test all(i -> isequal(mc.events[i].infection, resumed.events[i].infection), 1:21)
        @test all(j -> mc.statistics[j].risk.info.target_calls > 0, 1:20)
        @test mc.events[1].infection !== mc.events[end].infection
        for i in 1:21
            density = SIRRiskDensity(f.mcmc, mc.events[i], mc.transmission_network[i];
                                     condition_on_network=true)
            x = convert(Vector{Float64}, mc.risk_parameters[i])
            @test mc.log_posterior[i] ≈ LogDensityProblems.logdensity(density, x) atol=1e-7
        end
        if startswith(name, "nuts")
            samples = [s.risk.info for s in mc.statistics[9:end]]
            @test all(s -> !s.is_adapt && s.target_calls == s.gradient_calls, samples)
            @test all(s -> s.step_size == samples[1].step_size, samples)
        end
    end
end

@testset "Coordinate sections reconstruct off-grid joint scores" begin
    f = sir_fixture(:tn)
    anchor = [0.0001, 4.0, 0.1]
    base, h = replay_and_initial_rate(f, anchor)
    for x in CONDITIONAL_STARTS
        slices = map(1:3) do i
            y = copy(anchor)
            y[i] = x[i]
            replay_and_initial_rate(f, y)
        end
        rate = sum(last, slices) - 2h
        score = sum(p -> p[1]+log(p[2]), slices) - 2*(base+log(h)) - log(rate)
        actual, total = replay_and_initial_rate(f, x)
        @test total ≈ rate atol=1e-12
        @test score ≈ actual atol=1e-7
    end
end
