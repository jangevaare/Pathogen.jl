module ReproductionFigures

using Plots

# Pass one summary row per window. Put each mean at the right endpoint.
# A line through missing windows would suggest estimates we do not have.
function intervals(data, means, keep, flagged, labels, xlabel, ylabel; threshold=false)
    :chain in propertynames(data) && throw(ArgumentError("Use the summary with by_draw=false"))
    any(keep) || throw(ArgumentError("No supported estimates. Check the input table."))
    firstday, lastday = minimum(data.left), maximum(data.right)
    padding = (lastday-firstday)/40
    groups = unique(flagged[keep])
    # Leave room for the top of each interval and for points at zero.
    top = max(maximum(data.upper[keep]), maximum(means[keep]), threshold ? 1.0 : 0.0)
    scale = top == 0 ? 1.0 : top
    p = plot(; xlabel, ylabel, legend=:outertop, legend_columns=length(groups), gridalpha=0.12,
             xlims=(firstday, lastday+padding), ylims=(-0.045scale,1.09scale), size=(740,300))
    threshold && plot!(p, [firstday, lastday], [1,1]; label="", color="#566B77", linestyle=:dash)

    # Use the actual bounds. An equal-tail interval can exclude the mean.
    x, y = Float64[], Float64[]
    for i in findall(keep)
        append!(x, (data.right[i], data.right[i], NaN))
        append!(y, (data.lower[i], data.upper[i], NaN))
    end
    plot!(p, x, y; label="", color="#608194", linewidth=1.6)
    for (mask, shape, color, label) in ((keep .& .!flagged, :circle,  "#0069A6", labels[1]),
                                        (keep .& flagged,   :diamond, "#A54706", labels[2]))
        any(mask) || continue
        scatter!(p, data.right[mask], means[mask]; label, color, markershape=shape,
                 markersize=4, markerstrokewidth=0)
    end
    p
end

"""Plot the posterior mean and interval for windows with usable evidence."""
function instantaneous(rt; xlabel="Window end")
    intervals(rt, rt.Rt, rt.status .== :ok, rt.prior_only .> 0,
              ("Mean", "Some draws use only the prior"), xlabel, "Instantaneous R"; threshold=true)
end

"""Plot children per episode through the cutoff, given a nonempty cohort."""
function cohorts(table; xlabel="Cohort end")
    intervals(table, table.realized_R, table.nonempty .> 0, table.active_at_cutoff .> 0,
              ("None still active", "Some still active"),
              xlabel, "Children per episode")
end

end
