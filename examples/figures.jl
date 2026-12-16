# Display helpers for the four notebooks. All model inputs live in the notebooks.
using Plots.PlotMeasures: mm

gr(; dpi=125, fmt=:png, legend=false, titlefontsize=12, guidefontsize=10,
   tickfontsize=9, legendfontsize=9, margin=3mm, gridalpha=0.12,
   foreground_color="#27384C", foreground_color_legend=:transparent)

state_styles = Dict(State_S => ("Susceptible", "#1969A5"), State_E => ("Exposed", "#8444A0"),
                    State_I => ("Infectious", "#C24A16"), State_R => ("Removed", "#00796B"))
state_label(s) = first(state_styles[s])
state_color(s) = last(state_styles[s])

function save_figure(p, directory, filename)
    savefig(p, joinpath(directory, filename))
    return p
end

function trace_plot(chain, rows, labels, burnin)
    colors = ["#1969A5", "#C24A16", "#00796B", "#8444A0", "#AA3366", "#876400", "#334155"]
    risk_labels = isnothing(chain.substitution_model) ? labels : labels[1:end-1]
    p = plot(rows, chain.risk_parameters; label=permutedims(risk_labels), palette=colors,
             xformatter=:plain, yscale=:log10, yticks=10.0 .^ (-10:1),
             ylabel="Parameter value", legend=:outertop,
             legend_column=-1, size=(820, 325), linewidth=1.1)
    if !isnothing(chain.substitution_model)
        plot!(p, rows, chain.substitution_model; label=labels[end], linewidth=1.1,
              legend=:outertop, ylabel="Parameter value")
    end
    vline!(p, [burnin + 1]; color="#526477", linestyle=:dash, label="")
    return p
end

# Pathogen's vector-of-events recipe draws pointwise intervals across retained draws.
function count_plot(draws, state, times; reference=nothing, xlabel="Time", ylabel="People")
    color = state_color(state)
    p = plot(draws, state, times; credibleinterval=0.95, fillcolor=color, fillalpha=0.35,
             linecolor=color, linewidth=1.2, linealpha=1, title=state_label(state),
             xlabel, ylabel, legend=false, xlims=extrema(times))
    if !isnothing(reference)
        plot!(p, reference, state, first(times), last(times); seriestype=:steppost,
              linecolor="#142132", linewidth=1.4, label="", xlabel, ylabel)
    end
    return p
end

function network_plot(network, population, title; markersize=3, size=(420, 380))
    plot(network, population; title, size, markersize, markercolor="#176E88",
         markerstrokecolor=:white, markerstrokewidth=0.45, linecolor="#25364E",
         linewidth=1.1, framestyle=:none, titlefontcolor="#27384C", top_margin=5mm)
end

function degree_plot(network; ylabel="People")
    plot(network; xlabel="Mean number of outgoing links", ylabel,
         size=(660, 300), fillcolor="#256D91", linecolor=:white, linewidth=0.8)
end

function sir_counts(sim)
    p = plot(; xlabel="Time", legend=:outertop, legend_column=-1,
             xlims=(0, 200), ylims=(-2, 102), xticks=0:25:200, yticks=0:25:100)
    for s in (State_S, State_I, State_R)
        plot!(p, sim.events, s, 0.0, 200.0; label=state_label(s) * "  ", linecolor=state_color(s),
              seriestype=:steppost, linewidth=2, ylabel="People")
    end
    return p
end

function sir_snapshot(sim, t; markersize=3)
    colors = [state_color(s) for s in (State_S, State_I, State_R)]
    p = plot(sim.population, sim.events, t; title="Time $(Int(t))", titlefontsize=11,
             markersize, markercolor=permutedims(colors), markerstrokecolor=:white,
             markerstrokewidth=0.4, legend=false, framestyle=:none)
    plot!(p, sim, t; show_individuals=false, show_states=false, z_order=:back,
          linecolor="#526477", linealpha=0.75, framestyle=:none, titlefontcolor="#27384C")
    return p
end

function sir_overview(sim)
    snapshots = [sir_snapshot(sim, t) for t in (0.0, 10.0, 20.0, 30.0, 50.0)]
    layout = @layout [a{0.46h}; grid(1, 5)]
    plot(sir_counts(sim), snapshots...; layout, size=(820, 620))
end

function sir_frame(sim, t)
    counts = sir_counts(sim)
    vline!(counts, [t]; label="", color="#27384C", linewidth=1.6, xlims=(-4, 204))
    snapshot = sir_snapshot(sim, t; markersize=4)
    plot!(snapshot; top_margin=6mm, bottom_margin=4mm, titlelocation=(0.5, 1.04))
    layout = @layout [a{0.29w} b]
    plot(snapshot, counts; layout, size=(800, 395), dpi=100)
end
