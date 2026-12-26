# Show the two observed samples on alternative histories for the same hosts.
function episode_panel(draw, title)
    h = draw.history
    # The bar grows thicker from well to latent to infectious, even in greyscale.
    bars = Dict(:well => ("#E0E8F0", 0.04), :latent => ("#EFBD5B", 0.11),
                :spreading => ("#B64518", 0.18))
    panel = plot(; title, xlims=(-0.1, 6.1), ylims=(0.5, 2.5), xticks=0:6,
                 yticks=(1:2, ["B", "A"]), ygrid=false, legend=false, framestyle=:axes)
    for person in 1:2
        y = 3 - person
        dates = [first(h.window); [e.time for e in events_for(h, person)]; last(h.window)]
        for (a, b) in zip(dates, dates[2:end])
            color, halfheight = bars[state_at(h, person, a)]
            bar = Shape([a, b, b, a], y .+ [-halfheight, -halfheight, halfheight, halfheight])
            plot!(panel, bar; fillcolor=color, linecolor="#526477", linewidth=0.7, label="")
        end
    end
    entry = Dict(e.id => e.time for e in acquisitions(h))
    for link in draw.sources
        t = entry[link.child.id]
        y = 3 - link.child.individual
        if link.source === nothing
            scatter!(panel, [t], [y]; marker=:circle, color=:white,
                     markerstrokecolor="#223A52", markerstrokewidth=1.8, markersize=5)
        else
            parent = 3 - link.source.individual
            plot!(panel, [t, t], [parent, y]; arrow=true, color="#223A52", linewidth=1.8)
        end
    end
    scatter!(panel, [0, 5], [2, 2]; color="#00796B", marker=:diamond,
             markersize=7, markerstrokecolor=:white)
    scatter!(panel, [2], [2]; color="#223A52", marker=:xcross,
             markersize=6, markerstrokewidth=2)
    return panel
end

function episode_examples(chains, rows, connected)
    panels = Plots.Plot[]
    for (shared, title) in ((false, "Two origins"), (true, "One origin"))
        choices = findall(==(shared), connected)
        isempty(choices) && continue
        draw(index) = chains[index[2]].draws[rows[index[1]]]
        selected = argmin(index -> length(draw(index).history), choices)
        push!(panels, episode_panel(draw(selected), title))
    end
    xlabel!(last(panels), "Day")
    return plot(panels...; layout=(length(panels), 1), size=(760, 200 * length(panels)),
                margin=3mm)
end
