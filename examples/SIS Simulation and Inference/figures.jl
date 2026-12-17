# Plot data from the notebook. Every time is measured from entry.
sis_colors = (none="#345A80", recovered="#08786F", infectious="#BF4A1E",
              ink="#223A52", muted="#708294", grid="#DCE5EB")
sis_percent(p) = string(round(100 * p; digits=1), "%")

function test_result_plot(prior, posterior)
    labels = ("Never infected", "Infected earlier, now susceptible", "Infectious at the visit")
    colors = (sis_colors.none, sis_colors.recovered, sis_colors.infectious)
    p = plot(; framestyle=:none, grid=false, xlims=(-0.23, 1.01), ylims=(0.45, 2.55),
             size=(820, 198), legend=:outertop, legend_column=3, margin=3mm)
    for (y, weights, caption) in ((2, prior, "No test"), (1, posterior, "Negative test"))
        annotate!(p, -0.025, y, text(caption, 10, :right, sis_colors.ink))
        edge = 0.0
        for (value, label, color) in zip(weights, labels, colors)
            right = edge + value
            band = Shape([edge, right, right, edge], y .+ [-0.34, -0.34, 0.34, 0.34])
            plot!(p, band; fillcolor=color, linecolor=:white, linewidth=1.5,
                  label=y == 2 ? label : "")
            annotate!(p, (edge + right) / 2, y, text(sis_percent(value), 10, :white))
            edge = right
        end
    end
    return p
end

# Both people start susceptible. Each acquisition opens a bar and the next
# recovery closes it. The bar stops at the last day if recovery is later.
function infectious_bars!(p, path, person, row; width=4, color=sis_colors.infectious)
    dates = [e.time for e in events_for(path, person)]
    isodd(length(dates)) && push!(dates, last(path.window))
    for k in 1:2:length(dates)
        plot!(p, dates[k:k+1], [row, row]; linewidth=width, color, label="")
    end
    return p
end

function visit_timeline(path, visits, results; reveal=false)
    c = sis_colors
    days = 0:Int(last(path.window))
    labels = reveal ? ["B", "A"] : ["B  ·  known", "A  ·  hidden"]
    p = plot(; size=(840, 236), xlabel="Days since entry", xticks=days,
             xlims=(-0.12, last(days)+0.15), ylims=(0.45, 2.55), yticks=(1:2, labels),
             ygrid=false, legend=:outertop, legend_column=4, framestyle=:axes, margin=4mm)
    plot!(p, [NaN], [NaN]; color=c.infectious, linewidth=5, label="Infectious")
    for i in (1, 2)
        row = 3 - i
        hidden = i == 1 && !reveal
        plot!(p, [first(days), last(days)], [row, row]; color=hidden ? c.muted : c.grid,
              linestyle=hidden ? :dash : :solid, linewidth=hidden ? 1.1 : 2.5, label="")
        hidden || infectious_bars!(p, path, i, row; width=7)
    end
    for (value, marker, label, fill, edge) in (
        (false, :circle, "Negative", :white, c.none),
        (true, :diamond, "Positive", c.ink, :white),
        (missing, :xcross, "Missed", c.muted, c.muted))
        positions = visits[findall(isequal(value), results)]
        scatter!(p, last.(positions), 3 .- first.(positions); markershape=marker,
                 markercolor=fill, markerstrokecolor=edge, markersize=6.5,
                 markerstrokewidth=1.8, label)
    end
    return p
end

function history_panel(times, ever, infectious, paths)
    c = sis_colors
    days = 0:Int(last(times))
    p = plot(times, ever; color=c.none, linewidth=2.7,
             fillrange=infectious, fillcolor=c.recovered, fillalpha=0.13,
             label="Infected at least once by this day", ylabel="Probability",
             xticks=(days, fill("", length(days))), xlims=extrema(times), ylims=(0, 1),
             yticks=(0:0.25:1, ["0%", "25%", "50%", "75%", "100%"]),
             legend=:outertop, legend_column=2, framestyle=:axes)
    plot!(p, times, infectious; color=c.infectious, linewidth=2.7, label="Infectious on this day")
    for (data, color) in ((ever, c.none), (infectious, c.infectious))
        scatter!(p, [last(times)], [last(data)]; markercolor=color, markerstrokewidth=0,
                 markersize=3.2, label="")
        annotate!(p, last(times) - 0.1, last(data) + 0.068,
                  text(sis_percent(last(data)), 10, :right, color))
    end

    rows, chains = size(paths)
    ticks = [(j-0.5)*rows + 0.5 for j in 1:chains]
    raster = plot(; xlims=extrema(times), xticks=days,
                  ylims=(0.25, length(paths) + 0.75), yflip=true,
                  yticks=(ticks, ["Chain $j" for j in 1:chains]), ygrid=false,
                  framestyle=:axes, xlabel="Days since entry", ylabel="Sampled histories")
    for (row, path) in enumerate(vec(paths))
        plot!(raster, [first(times), last(times)], [row, row]; color=c.grid, linewidth=0.7)
        infectious_bars!(raster, path, 1, row; width=3.5)
    end
    hline!(raster, collect(rows:rows:(length(paths)-1)) .+ 0.5; color=c.muted, linealpha=0.45)
    return plot(p, raster; layout=(2, 1), size=(840, 545), link=:x, margin=4mm)
end

function running_plot(status, final_state)
    colors = ["#1969A5" "#CF6317" "#00796B" "#8444A0"]
    key = plot(fill(NaN, 1, 4); color=colors, linewidth=3, framestyle=:none,
               label=["Chain 1" "Chain 2" "Chain 3" "Chain 4"], legend=:top,
               legend_column=4, margin=0mm)
    function panel(values, title)
        n = size(values, 1)
        # Sample the horizontal axis more often near the beginning.
        rows = unique(round.(Int, exp.(range(log(10), log(n); length=250))))
        averages = cumsum(Float64.(values); dims=1)[rows, :] ./ rows
        plot(rows, averages; color=colors, linewidth=1.45, title,
             xlabel="Retained sweeps per chain", ylabel="Running mean",
             xscale=:log10, xlims=(10,n), framestyle=:axes, margin=4mm)
    end
    return plot(key, panel(status, "Ever infected"), panel(final_state, "Infectious on day 6");
                layout=@layout([a{0.12h}; b c]), size=(840, 316))
end
