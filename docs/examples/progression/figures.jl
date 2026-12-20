reporting_colors = (mild="#1969A5", severe="#B3401C", coverage="#E3EDF7", report="#172C46")

function surveillance_timeline(history, reports, groups)
    colors = reporting_colors
    key = plot(; framestyle=:none, legend=:top, legend_column=4, margin=0mm)
    plot!(key, [NaN]; label="Covered time", color=colors.coverage, linewidth=8)
    plot!(key, [NaN]; label="Mild illness", color=colors.mild, linewidth=4, linestyle=:dash)
    plot!(key, [NaN]; label="Severe illness", color=colors.severe, linewidth=4)
    scatter!(key, [NaN]; label="Report", markercolor=colors.report, markershape=:diamond,
             markersize=5, markerstrokewidth=0)

    recoveries = Dict(event.individual => event.time for event in history
                      if event.transition in (:mild_recovery, :severe_recovery))
    first_day, last_day = history.window
    days = Int(first_day):Int(last_day)
    panels = map(enumerate(groups)) do (index, group)
        show_time = index == length(groups)
        ids = group.people
        panel = plot(; title=group.title, titlelocation=:left, legend=false,
                     xlims=history.window, ylims=(first(ids)-0.55, last(ids)+0.55),
                     xticks=(days, show_time ? string.(days) : fill("", length(days))),
                     yticks=(ids, string.(ids)), yflip=true, ygrid=false, framestyle=:axes,
                     xlabel=show_time ? "Days since start of follow-up" : "",
                     left_margin=5mm, right_margin=5mm, bottom_margin=show_time ? 3mm : 0mm)
        for (first_covered, last_covered) in group.coverage
            vspan!(panel, [first_covered, last_covered]; fillcolor=colors.coverage, linealpha=0)
        end
        for event in acquisitions(history)
            i = event.individual
            i in ids || continue
            mild = event.transition == :mild_onset
            color = mild ? colors.mild : colors.severe
            plot!(panel, [event.time, get(recoveries, i, last_day)], [i, i];
                  color, linewidth=3.5, linestyle=mild ? :dash : :solid)
        end
        for report in reports
            report.individual in ids || continue
            scatter!(panel, [report.time], [report.individual]; markershape=:diamond,
                     markersize=4.5, markercolor=colors.report, markerstrokecolor=:white,
                     markerstrokewidth=0.8)
        end
        return panel
    end
    layout = @layout [a{0.075h}; b{0.34h}; c{0.34h}; d]
    return plot(key, panels...; layout, size=(740, 600))
end

function recording_probabilities(onset_days, schedules, probabilities)
    colors = reporting_colors
    key = plot(; framestyle=:none, legend=:top, legend_column=4, margin=0mm)
    for (label, color, marker) in (("Mild", colors.mild, :circle), ("Severe", colors.severe, :diamond))
        plot!(key, [NaN]; label, color, marker, markerstrokewidth=0, linewidth=2.7)
        plot!(key, [NaN]; label=label * " (forced)", color, marker, markerstrokewidth=0,
              linestyle=:dash, linewidth=2.2)
    end
    panels = map(enumerate(schedules)) do (index, schedule)
        panel = plot(; title=schedule.title, xlabel="Day of illness onset",
                     ylabel=index == 1 ? "Probability of a report" : "",
                     xlims=(0, last(onset_days)), ylims=(0, 1), framestyle=:axes,
                     xticks=0:6, yticks=0:0.25:1, left_margin=4mm, right_margin=5mm)
        for (a, b) in schedule.coverage
            vspan!(panel, [a, b]; fillcolor=colors.coverage, linealpha=0)
        end
        unforced, forced = probabilities[index]
        for (col, color) in enumerate((colors.mild, colors.severe))
            plot!(panel, onset_days, unforced[:, col]; linewidth=2.7, color)
            plot!(panel, onset_days, forced[:, col]; linewidth=2.2, linestyle=:dash, color)
            marker = col == 1 ? :circle : :diamond
            for (offset, values) in enumerate((unforced, forced))
                stride = max(1, length(onset_days) ÷ 6)
                indices = (1 + (offset - 1)*(stride ÷ 2)):stride:length(onset_days)
                scatter!(panel, onset_days[indices], values[indices, col]; color, marker,
                         markersize=3.5, markerstrokewidth=0)
            end
        end
        return panel
    end
    layout = @layout [a{0.15h}; b c]
    return plot(key, panels...; layout, size=(780, 330))
end

function ascertainment_plot(grid, priors, posteriors, fixed_value)
    color = reporting_colors.severe
    key = plot(; framestyle=:none, legend=:top, legend_column=3, margin=0mm)
    plot!(key, [NaN]; label="Prior", linewidth=1.6, linestyle=:dash, color)
    plot!(key, [NaN]; label="Posterior given known courses", linewidth=2.5, color)
    plot!(key, [NaN]; label="Fixed value", linewidth=1.6, linestyle=:dot, color="#172C46")
    upper = 1.08 * max(maximum(maximum, posteriors), maximum(maximum(pdf.(prior, grid)) for prior in priors))
    panels = map(enumerate(zip(priors, posteriors))) do (index, (prior, posterior))
        panel = plot(grid, posterior; title=index == 1 ? "Uniform prior" : "Informative prior",
                     xlabel="Probability of attempting a report",
                     ylabel=index == 1 ? "Density" : "", xlims=(0, 1), ylims=(0, upper),
                     fillrange=0, fillcolor=color, fillalpha=0.15, color, linewidth=2.5,
                     framestyle=:axes, left_margin=4mm, right_margin=5mm)
        plot!(panel, grid, pdf.(prior, grid); color, linewidth=1.6, linestyle=:dash)
        vline!(panel, [fixed_value]; color="#172C46", linewidth=1.6, linestyle=:dot)
        return panel
    end
    layout = @layout [a{0.15h}; b c]
    return plot(key, panels...; layout, size=(780, 330))
end
