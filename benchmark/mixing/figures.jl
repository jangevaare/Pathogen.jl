# Regenerate plots from existing comparison directories without sampling.
include("plots.jl")
include("history_summary.jl")
include("history_plot.jl")
include("pair_check.jl")

function draw_comparison(dir, variants)
    folders = [joinpath(dir, name) for name in variants]
    runs = run_info.(folders)
    model = only(unique(r.settings["model"] for r in runs))
    output = joinpath(dir, "figures")
    mkpath(output)
    for r in runs
        trace_file(r.folder, joinpath(output, r.name * ".png"))
    end
    if model in ("tn", "phylo", "phylo_ascertained")
        summarize_histories(output, folders)
        history_budgets(output, folders)
        history_plot(output, joinpath(output,"people.png"); variants=collect(variants))
        # Exploratory pairs identified after the first TN and PhyloILM fits.
        if model == "tn"
            for (i,j) in ((22,83), (35,82), (58,59))
                pair_check(output, i, j, folders)
            end
        elseif model == "phylo"
            pair_check(output, 57, 26, folders)
        end
    end
    println("Figures saved in ", abspath(output))
end

if abspath(PROGRAM_FILE) == @__FILE__
    isempty(ARGS) && error("Expected SUITE_DIRECTORY [VARIANT...]")
    dir = first(ARGS)
    variants = length(ARGS) > 1 ? ARGS[2:end] :
        filter(name -> isfile(joinpath(dir, name, "settings.toml")), readdir(dir))
    isempty(variants) && error("No sampler results found in $dir")
    draw_comparison(dir, variants)
end
