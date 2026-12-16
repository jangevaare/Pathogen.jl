# Microbenchmarks on one accepted state. These exclude simulation, tuning,
# setup for reusable workspaces and construction of the chosen history.
include("run.jl")

function measure_kernel(label, f, reps)
    f()
    batches = map(1:5) do _
        GC.gc()
        sample = @timed for _ in 1:reps
            f()
        end
        (seconds=sample.time/reps, bytes=sample.bytes/reps)
    end
    return (; kernel=label, reps, microseconds=1e6*median(getproperty.(batches,:seconds)),
             bytes=median(getproperty.(batches,:bytes)))
end

function rebuild_tree(attach!, edges)
    tree = Tree()
    addnode!(tree)
    for edge in edges
        attach!(tree, edge.source, edge.length)
    end
    return tree
end

function kernel_costs(model; reps=100)
    f = sir_fixture(model)
    p = sir_start(f; attempts=500)
    m, rng = p.mcmc, p.rng
    sampler = EpidemicSampler(event_times=BatchedEventMoves(0.2; batches=3))
    iterate!(rng, m, 20, sampler; progress=false)
    mc = only(m.markov_chains)
    e, net, risk = last(mc.events), last(mc.transmission_network), last(mc.risk_parameters)
    n = length(e.infection)
    work, cache = Pathogen.LikelihoodWorkspace(SIR,n), Pathogen.TransmissionRateCache(n)
    args = (risk, m.risk_functions, e, m.population, m.starting_states)
    full() = first(Pathogen.loglikelihood(args...; workspace=work))
    cached() = first(Pathogen.loglikelihood(args...; workspace=work, transmission_rate_cache=cache))
    @assert full() ≈ cached()
    rows = NamedTuple[]
    function measure(label, f)
        push!(rows, (; model, measure_kernel(label, f, reps)...))
    end
    measure("full_replay", full)
    measure("cached_rates", cached)
    measure("network_statistics", () -> network_statistics(net, e))
    if model != :tn
        make_tree() = Pathogen._tree_data(m, e, net)
        tree, data = make_tree()
        edges = [tree.branches[i] for i in 1:length(tree.branches)]
        for attach! in (branch!, Pathogen._append_tree_branch!)
            @assert rebuild_tree(attach!, edges).branches == tree.branches
        end
        sm = last(mc.substitution_model)
        w = Pathogen.PhyloModels.LikelihoodWorkspace(tree, data)
        fresh() = Pathogen.PhyloModels.loglikelihood(tree, sm, data)
        reuse() = Pathogen.PhyloModels.loglikelihood!(w, sm, data)
        @assert fresh() == reuse()
        measure("tree_and_leaf_data", make_tree)
        measure("branches_general", () -> rebuild_tree(branch!, edges))
        measure("branches_contiguous", () -> rebuild_tree(Pathogen._append_tree_branch!, edges))
        measure("sequence_fresh", fresh)
        measure("sequence_same_tree", reuse)
    end
    return DataFrame(rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    folder = only(ARGS)
    record_run(folder, (; metadata()..., seed=SIR_DATA_SEED, attempts=500, reps=100)) do
        rows = map(kernel_costs, (:tn, :phylo, :phylo_ascertained))
        CSV.write(joinpath(folder,"kernels.csv"), reduce(vcat, rows))
    end
end
