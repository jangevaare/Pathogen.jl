# One command for the principal paired SIR comparisons. Use a fresh folder.
include("continuous.jl")
include("costs.jl")
include("dispersed.jl")

const MAIN_SUITES = ("events", "fixed", "risk")
const SIR_COMPARISONS = Dict(
    "events" => ("b5", "b20", "gibbs", "linked", "linked_shift"),
    "fixed" => RISK_METHODS,
    "risk" => ("ordinary", RISK_METHODS...),
    "metric" => ("nuts_diag", "nuts", "slice", "ordinary"),
    "combined" => ("ordinary", "raw", "transformed", "slice", "nuts_diag90"),
    "pairs" => ("linked", "swap0.1", "swap1", "swap2"),
    "stress" => ("swap1", "linked", "b5"),
    "reversal" => ("linked", "linked_rev100", "swap0.1", "swap0.1_rev100"),
    "phylo" => ("b5", "b20", "split", "linked5", "window0.5", "window0.5_parents4",
                "window0.5_rev80_parents4", "window0.5x10_rev80_parents4"),
    "ascertained" => ("linked5", "linked5_parents4"))

function summarize_suite(output, variants)
    folders = [joinpath(output, s) for s in variants]
    table = compare(folders)
    CSV.write(joinpath(output, "diagnostics.csv"), table)
    costs = DataFrame(run_costs.(run_info.(folders)))
    CSV.write(joinpath(output, "costs.csv"), costs)
    return table
end

function compare_sir(output; smoke=false, suites=MAIN_SUITES)
    ispath(output) && error("Choose a new output directory")
    !isempty(suites) && allunique(suites) && all(s -> haskey(SIR_COMPARISONS, s), suites) ||
        error("Choose distinct suites from $(sort(collect(keys(SIR_COMPARISONS))))")
    total, attempts = smoke ? (100, 100) : (10_000, 5_000)
    phylo_total = smoke ? 100 : 5_000
    settings = (; metadata()..., tn_total=total, phylo_total, attempts, suites=collect(suites), smoke)
    record_run(output, settings) do
        for suite in suites
            dir = joinpath(output, suite)
            report(output, "$suite started")
            variants = SIR_COMPARISONS[suite]
            if suite in ("phylo","ascertained")
                model = suite == "phylo" ? :phylo : :phylo_ascertained
                run_suite(dir, model, phylo_total, attempts, variants)
            elseif suite == "fixed"
                fixed_suite(dir, total; methods=variants)
            elseif suite in ("risk","metric","combined")
                reversals = suite == "combined" ? 100 : 0
                initializer = suite == "combined" ? dispersed_start : sir_start
                full_risk_suite(dir, total, attempts; events=SIRTimeGibbs(; link_rate=1.0, reversals),
                                methods=variants, initializer)
            else
                initializer = suite == "stress" ? dispersed_start : sir_start
                run_suite(dir, :tn, total, attempts, variants; initializer)
            end
            report(output, "$suite chains saved")
        end
        # Summary calculation is outside the timed transitions and setup.
        for suite in suites
            summarize_suite(joinpath(output, suite), SIR_COMPARISONS[suite])
            report(output, "$suite tables saved")
        end
    end
    smoke && println("Smoke test only. These chains are too short for inference.")
    println("Results saved in ", abspath(output))
end

if abspath(PROGRAM_FILE) == @__FILE__
    paths = filter(x -> !(x in ("--smoke","--figures")), ARGS)
    isempty(paths) && error("Expected OUTPUT_DIRECTORY [SUITE...] [--smoke] [--figures]")
    suites = length(paths) == 1 ? MAIN_SUITES : paths[2:end]
    compare_sir(first(paths); suites, smoke="--smoke" in ARGS)
    if "--figures" in ARGS
        # Load plotting only after every timed transition has finished.
        include("figures.jl")
        for suite in suites
            draw_comparison(joinpath(first(paths), suite), SIR_COMPARISONS[suite])
        end
    end
end
