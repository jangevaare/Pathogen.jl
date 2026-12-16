# Run from the repository root with Julia 1.11 or later.
# julia --project=benchmark/mixing examples/sampler_swaps.jl --smoke
# Add --phylo to switch the substitution sampler instead of the risk sampler.
using Pathogen, Random, CSV, Plots
import AbstractMCMC, LogDensityProblems, MCMCDiagnosticTools, SliceSampling
include(joinpath(@__DIR__, "..", "benchmark", "mixing", "fixtures.jl"))

function sampler_swaps(output; smoke=false, phylo=false)
    isdir(output) && !isempty(readdir(output)) && error("Choose an empty output directory")
    mkpath(output)
    fit = sir_fixture(phylo ? :phylo : :tn).mcmc
    start!(MersenneTwister(1224), fit, 4; attempts=smoke ? 100 : 5_000, progress=false)
    @assert length(fit.markov_chains) == 4

    # Keep these blocks, the starting points and the streams paired.
    dates = phylo ? SIRTimeGibbs(link_rate=1.0, infection_window=0.5, reversals=80) :
                    SIRTimeGibbs(link_rate=1.0, reversals=100)
    parents = phylo ? ParentMove(proposals=4) : ConditionalNetworkDraw(condition_on_network=true)
    warmup, retained = smoke ? (20, 80) : (500, 2_000)
    # Include a pair that mixed slowly without the joint reversals.
    # Different chains can agree on the mean date and disagree on the order.
    middle = phylo ? 63 : 50
    # The original PhyloILM fixture estimates a sparks parameter while its
    # risk function returns zero for every person, so the prior is all it sees.
    options = (graph=true, event_ids=(13,22,middle,83),
               parents=((22,83),(83,22),phylo ? (20,30) : (61,98)),
               prior_only=phylo ? ("ϵ₁",) : (),
               custom=(early_to_middle=d -> d.events.infection[middle]-d.events.infection[13],
                       earlier_22_than_83=d -> d.events.infection[22] < d.events.infection[83]))
    panels = ("κ₁", phylo ? "λ" : "Ωr₁", "log_posterior",
              "mean_infection_time", "infection_time_$middle", "early_to_middle",
              phylo ? "ϵ₁" : "largest_cluster_size", "max_secondary_cases",
              phylo ? "parent_20_to_30" : "parent_61_to_98",
              "infection_time_22", "earlier_22_than_83", "parent_22_to_83")

    for (name, step) in (("metropolis", TransformedMH()), ("slice", SliceUpdate()))
        sampler = EpidemicSampler(risk_parameters=phylo ? AdaptiveMH() : step,
                                  substitution_parameters=phylo ? step : AdaptiveMH(),
                                  event_times=dates, transmission_network=parents)
        result = sample_epidemic(MersenneTwister(218), fit, sampler, retained;
                                  warmup, keep_warmup=true, progress=false)
        # Diagnostics automatically omit warmup. Plot thinning never enters the table.
        table = diagnostics(result; options...)
        CSV.write(joinpath(output, "$name.csv"), table)
        CSV.write(joinpath(output, "$name-blocks.csv"), sampler_statistics(result))
        trace = diagnostic_trace(result; options..., quantities=panels, thin=smoke ? 1 : 4)
        savefig(plot(trace; layout=(4,3), size=(1350,1140)), joinpath(output, "$name.png"))
        println(name, "   ", retained, " retained sweeps per chain")
        show(stdout, MIME"text/plain"(), table[in.(table.quantity, Ref(panels)),
             [:quantity, :mean, :rhat, :ess_bulk, :ess_tail, :mcse_mean, :unchanged_chains, :status]])
        println()

        more = sample_epidemic(result, 5; progress=false)
        @assert more[1,1].sweep == warmup + retained + 1
        @assert result[end,1].sweep == warmup + retained
    end
    smoke && println("Smoke test only. These draws are too short for inference.")
    println("Results saved in ", abspath(output))
end

if abspath(PROGRAM_FILE) == @__FILE__
    paths = filter(x -> !(x in ("--smoke","--phylo")), ARGS)
    folder = isempty(paths) ? mktempdir(; cleanup=false) : only(paths)
    sampler_swaps(folder; smoke="--smoke" in ARGS, phylo="--phylo" in ARGS)
end
