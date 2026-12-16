using Test
isdefined(@__MODULE__, :run_suite) || include("run.jl")
isdefined(@__MODULE__, :compare) || include("summarize.jl")

@testset "Fit and production caps use observed chunk boundaries" begin
    fast = (costs=[1.0,2,4,6,7], initialization=1.0, warmup_time=1.0)
    slow = (costs=[2.0,4,7,10,13], initialization=0.5, warmup_time=3.0)
    @test budget_prefixes([fast, slow]) == (7.0, [5,3])
    @test budget_prefixes([fast, slow]; include_setup=true) == (9.0, [5,2])
    expensive = merge(slow, (initialization=15.0,))
    @test budget_prefixes([fast,expensive]; include_setup=true) == (9.0,[5,0])
end

@testset "Paired timing preserves the start and all retained sweeps" begin
    f = sir_fixture(:tn)
    p = timed_sir_start(f; attempts=100)
    sampler = configuration(f, "b5")
    mktempdir() do folder
        settings = (; seeds=[p.seed], warmup=7, total=23, attempts=p.attempts, model="tn")
        for (i, name) in enumerate(("a", "b"))
            dir = joinpath(folder, name)
            record_run(dir, settings) do
                timed_chain(dir, f, p, sampler, 23, 7, i == 1 ? 5 : 23, i == 1 ? 3 : 0)
            end
        end
        a, b = run_info.(joinpath.(folder, ["a","b"]))
        @test a.ends == [12,17,22,23]
        @test b.ends == [23]
        @test length(only(p.mcmc.markov_chains)) == 0
        @test isequal(read_draws(a).values, read_draws(b).values)
        direct = deepcopy(p.mcmc)
        iterate!(copy(p.rng), direct, 23, sampler; adapt_until=7, progress=false)
        expected = diagnostic_draws(direct; burnin=7, quantities(f,direct)...)
        @test isequal(expected.values, read_draws(a; first=8).values)
        history = deserialize(joinpath(a.folder, "history-$(p.seed).jls"))
        @test history.first_sweep == 8 && history.seed == p.seed
        @test size(history.infection) == size(history.removal) == size(history.source) == (16,100)
        mc = only(direct.markov_chains)
        @test isequal(history.infection[1,:], mc.events[9].infection)
        @test isequal(history.removal[end,:], mc.events[24].removal)
        @test history.source[1,:] == [Pathogen._diagnostic_parent(mc.transmission_network[9], j) for j in 1:100]
        @test read(joinpath(a.folder, "start-$(p.seed).sha256")) ==
              read(joinpath(b.folder, "start-$(p.seed).sha256"))
        t = compare([a.folder, b.folder]; matched=false)
        @test all(==(16), t.draws)
        @test t.quantity == repeat(expected.names, 2)
        # A new indicator measured from the saved histories must use the
        # very same timing prefix and exclude later draws.
        custom = (names=["x"], roles=[:sampled], chains=[p.seed], sweeps=[8:23],
                  values=[reshape(collect(1.0:16.0), 16, 1)])
        extra = Dict(a.folder => custom)
        prefix = table(a, 17, a.costs[2], "fit_cap", extra)
        @test prefix.draws == [10] && prefix.mean == [5.5]
        @test prefix.seconds == [a.costs[2]]
        @test prefix.total_seconds ≈ [a.costs[2]+a.initialization+a.warmup_time]
        wrong = Dict(a.folder => merge(custom, (sweeps=[7:22],)))
        @test_throws ErrorException table(a, 17, a.costs[2], "fit_cap", wrong)
        write(joinpath(b.folder,"start-$(p.seed).sha256"), "mismatch")
        @test_throws ErrorException compare([a.folder,b.folder])
    end
end

@testset "Pairing checks compare input values across independent initializations" for model in (:tn, :phylo)
    a = sir_start(sir_fixture(model); attempts=100)
    b = sir_start(sir_fixture(model); attempts=100)
    @test initial_fingerprint(a) == initial_fingerprint(b)
    flags = only(only(b.mcmc.markov_chains).transmission_network).external
    flags[1] = !flags[1]
    @test initial_fingerprint(a) != initial_fingerprint(b)
    flags[1] = !flags[1]
    @test initial_fingerprint(a) == initial_fingerprint(b)
    rand(b.rng)
    @test initial_fingerprint(a) != initial_fingerprint(b)
end
