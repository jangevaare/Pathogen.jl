# Render the per-person summaries without loading the chain files again.
using CSV, DataFrames
import Plots

function history_plot(folder, destination; variants=String[])
    read_table(name) = CSV.read(joinpath(folder, "$name.csv"), DataFrame; missingstring="NA")
    dates, parents = read_table("history_diagnostics"), read_table("parent_diagnostics")
    model = only(unique(dates.model))
    runs = unique(select(dates, :variant, :run_directory))
    allunique(runs.variant) || error("Use unique variant names for this chart")
    labels = isempty(variants) ? String.(runs.variant) : variants
    allunique(labels) && all(x -> x in runs.variant, labels) ||
        error("Choose distinct variants from $(runs.variant)")
    ids = 1:maximum(dates.id)
    row = Dict(label => i for (i,label) in enumerate(labels))
    function panel(data, field, title, limits, palette)
        matrix = fill(NaN, length(labels), length(ids))
        for r in eachrow(data)
            haskey(row, r.variant) || continue
            value = r[field]
            ismissing(value) && continue
            matrix[row[r.variant],r.id] = clamp(value, limits...)
        end
        scale = collect(range(limits[1], limits[2]; length=5))
        return Plots.heatmap(ids, eachindex(labels), matrix; yflip=true, ytickfontsize=9,
            yticks=(1:length(labels), labels), xticks=[1; collect(5:5:last(ids))],
            xlims=(0.5,last(ids)+0.5), ylims=(0.5,length(labels)+0.5),
            colorbar_ticks=scale, left_margin=6 * Plots.mm,
            clims=limits, color=Plots.cgrad(palette), background_color_inside="#d3d8df",
            title, titlefontsize=11, framestyle=:box, grid=false, tick_direction=:out)
    end
    # The first change of hue is at 1.01. Darker cells saturate at 1.10.
    colors = ["#f3faf7","#ccecdf","#fceaac","#f7d48b","#f6bf78","#f29860",
              "#ed7658","#db574c","#c33949","#9d2745","#681c38"]
    panels = [panel(dates[dates.kind .== kind,:], :rhat, title, (1.0,1.1), colors)
              for (kind,title) in (("infection_time", "Infection time"),
                                   ("centered_infection_time", "Infection time relative to the draw mean"),
                                   ("removal_time", "Removal time"),
                                   ("infectious_duration", "Infectious duration"))]
    push!(panels, panel(parents, :max_tv, "Largest difference in source distributions between chains (total variation)",
                        (0.0,1.0), ["#f3faf7", "#aed3e6", "#5886b8", "#2b4272"]))
    Plots.xlabel!(last(panels), "Population ID")
    header = "$model   /   split R-hat for each date or duration (capped at 1.10)   ·   grey cells have no estimate"
    # Some backends select their own colorbar ticks even for two short rows.
    chart = Plots.plot(panels...; layout=(5,1), size=(1390, max(1080, 570+100length(labels))),
                      plot_title=header, plot_titlefontsize=13)
    Plots.savefig(chart, destination)
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 2 || error("Expected INPUT_DIRECTORY OUTPUT.png [VARIANT...]")
    history_plot(ARGS[1], ARGS[2]; variants=ARGS[3:end])
end
