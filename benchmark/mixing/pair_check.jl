# Post-hoc checks when two recipients might switch order or sources.
# julia --project=benchmark/mixing benchmark/mixing/pair_check.jl OUTPUT I J RUN_DIRECTORY...
isdefined(@__MODULE__, :read_histories) || include("history_summary.jl")
import Plots

function pair_draws(histories, i, j)
    n = size(first(histories).infection, 2)
    1 <= i <= n && 1 <= j <= n && i != j || throw(ArgumentError("Use distinct population IDs"))
    names = ["infection_time_$i", "infection_time_$j", "gap_$(j)_minus_$i",
             "earlier_$(i)_than_$j", "parent_$(i)_to_$j", "parent_$(j)_to_$i"]
    sweeps = [h.first_sweep:(h.first_sweep + size(h.infection, 1) - 1) for h in histories]
    values = map(histories) do h
        a, b = h.infection[:,i], h.infection[:,j]
        all(isfinite, a) && all(isfinite, b) ||
            error("The order indicator needs two finite infections throughout")
        all(>=(0), h.source[:,i]) && all(>=(0), h.source[:,j]) ||
            error("Missing parent assignment for an acquired case")
        hcat(a, b, b .- a, a .< b, h.source[:,j] .== i, h.source[:,i] .== j)
    end
    return (; names, roles=fill(:sampled,length(names)), chains=[h.seed for h in histories],
             sweeps, values)
end

function pair_check(output, i, j, folders; width=100)
    width > 0 && !isempty(folders) || throw(ArgumentError("Provide runs and a positive display width"))
    series = Dict{String,NamedTuple}()
    panels = Plots.Plot[]
    for folder in folders
        run = run_info(folder)
        d = pair_draws(read_histories(run), i, j)
        series[run.folder] = d
        # Plot binned indicator frequencies so that binary traces remain
        # legible. Each diagnostic uses every original sweep up to its cutoff.
        for (index, title) in ((4, "Infection $i before $j"), (5, "$i transmitted to $j"),
                               (6, "$j transmitted to $i"))
            panel = Plots.plot(; title="$(run.name)    /    $title", titlefontsize=10,
                               legend=isempty(panels) ? :topright : false, ylim=(-0.04,1.04),
                               xlabel="Completed sweep", ylabel="Fraction", gridalpha=0.2)
            for (k,x) in enumerate(d.values)
                groups = [a:min(a+width-1,size(x,1)) for a in 1:width:size(x,1)]
                midpoint = [mean(d.sweeps[k][r]) for r in groups]
                Plots.plot!(panel, midpoint, [mean(view(x,r,index)) for r in groups];
                            label="Chain $k", color=k, linewidth=1.2, alpha=0.78)
            end
            push!(panels, panel)
        end
    end
    mkpath(output)
    CSV.write(joinpath(output, "pair-$i-$j.csv"), compare(folders; series))
    chart = Plots.plot(panels...; layout=(length(folders),3),
                       size=(1390,300length(folders)+70), plot_titlefontsize=13,
                       plot_title="Retained sweeps only    /    fractions in groups of $width sweeps")
    Plots.savefig(chart, joinpath(output, "pair-$i-$j.png"))
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 4 || error("Expected OUTPUT ID ID RUN_DIRECTORY...")
    pair_check(ARGS[1], parse(Int,ARGS[2]), parse(Int,ARGS[3]), ARGS[4:end])
end
