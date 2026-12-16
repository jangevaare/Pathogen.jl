using Test
isdefined(@__MODULE__, :dispersed_start) || include("dispersed.jl")
isdefined(@__MODULE__, :SIRRiskDensity) || include("sir_density.jl")

@testset "Paired stress test of earlier and later infection times" for model in (:tn, :phylo)
    f = sir_fixture(model)
    for seed in (11235, 11238)
        base = sir_start(f, seed; attempts=100)
        stress = timed_sir_start(f, seed; attempts=100, initializer=dispersed_start)
        m, mc = stress.mcmc, only(stress.mcmc.markov_chains)
        original = only(base.mcmc.markov_chains)
        a, b = only(original.events), only(mc.events)
        @test rand(copy(base.rng), UInt64, 16) == rand(copy(stress.rng), UInt64, 16)
        @test isequal(a.removal, b.removal)
        @test only(mc.transmission_network).internal == only(original.transmission_network).internal
        ids = findall(isfinite, a.infection)
        sign = seed == 11235 ? -1 : 1
        @test all(sign .* (b.infection[ids] .- a.infection[ids]) .>= 0)
        @test sign * mean(b.infection[ids] .- a.infection[ids]) > 0
        @test_throws ArgumentError disperse_infections!(m, 1)
        iterate!(stress.rng, m, 3, EpidemicSampler(event_times=SIRTimeGibbs()); progress=false)
        @test_throws ErrorException disperse_infections!(m, -0.5)
        for i in 1:4
            e, net = mc.events[i], mc.transmission_network[i]
            target = SIRRiskDensity(m, e, net; condition_on_network=true)
            expected = LogDensityProblems.logdensity(target, convert(Vector{Float64}, mc.risk_parameters[i]))
            if model == :phylo
                sm = mc.substitution_model[i]
                tree, data = Pathogen._tree_data(m, e, net)
                expected += Pathogen.PhyloModels.loglikelihood(tree, sm, data) +
                            Pathogen.logprior(sm, m.substitution_model_prior)
            end
            @test expected ≈ mc.log_posterior[i] atol=1e-7 rtol=1e-11
        end
    end
end
