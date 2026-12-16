# Plot saved scalar series without recomputing a network or a diagnostic.
isdefined(@__MODULE__, :run_info) || include("summarize.jl")
import Plots

function trace_panels(draws)
    names = draws.names
    start = findfirst(==("log_posterior"), names)
    start === nothing && return names
    parameters = names[1:start-1]
    times = filter(s -> startswith(s, "infection_time_") && s != "infection_time_span", names)
    parents = filter(s -> startswith(s, "parent_"), names)
    timing = ["mean_infection_time", times[cld(length(times), 2)]]
    for k in ("early_to_middle", "mean_infectious_duration", "mean_latency_duration")
        k in names && push!(timing, k)
    end
    graph = ["external_source_count", "largest_cluster_size", "max_secondary_cases", last(parents)]
    if "log_intensity_at_d0" in names
        return [parameters[1:3]; "log_intensity_at_d0"; timing; graph]
    end
    # Prefer the absolute timing and a gap if there are extra substitution parameters.
    keep = 12 - length(parameters) - length(graph) - 1
    return [parameters; "log_posterior"; timing[1:min(length(timing),keep)]; graph]
end

function trace_file(folder, filepath; max_points=550, quantities=nothing)
    max_points > 0 || throw(ArgumentError("Specify a positive number of plotted points"))
    run = run_info(folder)
    draws = read_draws(run)
    panels = isnothing(quantities) ? trace_panels(draws) : quantities
    thin = cld(run.settings["total"], max_points)
    trace = diagnostic_trace(draws; quantities=panels, warmup=run.warmup, thin)
    ncols = min(3, length(panels))
    nrows = cld(length(panels), ncols)
    # Keep a panel's scale independent of all other quantities, including probabilities.
    title = "$(run.settings["model"])   /   $(run.name)     ·     every $thin sweeps"
    fig = Plots.plot(trace; layout=(nrows, ncols), size=(470ncols, 270nrows+60),
                     plot_title=title, plot_titlefontsize=12, linealpha=0.68, linewidth=0.85)
    Plots.savefig(fig, filepath)
    return filepath
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 2 || error("Expected OUTPUT_DIRECTORY RUN_DIRECTORY...")
    mkpath(ARGS[1])
    for folder in ARGS[2:end]
        println(trace_file(folder, joinpath(ARGS[1], basename(folder) * ".png")))
    end
end
