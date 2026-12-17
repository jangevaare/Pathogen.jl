# Shared by the opt-in MCMC comparisons. These scripts use the examples
# environment, so the plotting and diagnostic packages stay out of Pathogen.
using CSV, DataFrames, Statistics, Plots
import MCMCDiagnosticTools as Diagnostics

function run_directory(name)
    folder = isempty(ARGS) ? mktempdir(; cleanup=false) : mkpath(ARGS[1])
    println("Writing ", name, " results to ", abspath(folder))
    println("Julia ", VERSION, ", Pathogen ", pkgversion(Pathogen),
            ", MCMCDiagnosticTools ", pkgversion(Diagnostics), ", threads ", Threads.nthreads())
    return folder
end

# Tail ESS is the smaller ESS of two quantile indicators, x <= q. With
# ties at the maximum, the upper indicator can be identically one. The
# autocorrelation of a constant is undefined. Roundoff when centering a
# long constant series can otherwise produce a finite, misleading ESS.
function tail_ess(x, maxlag)
    quantile(vec(x), 0.95) == maximum(x) && return NaN
    return Diagnostics.ess(x; kind=:tail, maxlag)
end

# Every draw, in iteration by chain order, goes into the diagnostics. Only
# the figure uses block averages so that slow movement stays visible.
function assess(folder, label, series, seconds; reference=Dict(), pilot=false, extra=Dict())
    results = DataFrame()
    panels = Plots.Plot[]
    for (name, data) in series
        x = Float64.(data)
        n, chains = size(x)
        @assert chains == 4 && all(isfinite, x)
        maxlag = min(n ÷ 2 - 1, 2000)
        r = Diagnostics.rhat(x; kind=:rank)
        bulk = Diagnostics.ess(x; kind=:bulk, maxlag)
        tail = tail_ess(x, maxlag)
        se = Diagnostics.mcse(x; kind=mean, maxlag)
        exact = get(reference, name, missing)
        flags = String[]
        (!isfinite(r) || r > 1.01) && push!(flags, "check Rhat")
        (!isfinite(bulk) || bulk < 400) && push!(flags, "check bulk")
        !isfinite(tail) ? push!(flags, "tail undefined") : tail < 400 && push!(flags, "check tail")
        mu = mean(x)
        if !ismissing(exact) && !pilot
            @assert isfinite(se) && abs(mu - exact) <= 6se (label, name, mu, exact, se)
        end
        means = vec(mean(x; dims=1))
        elapsed = seconds + get(extra, name, 0.0)
        push!(results, (; name, n, chains, mean=mu, exact, mcse=se, rhat=r, bulk, tail,
                        elapsed, bulk_per_s=bulk/elapsed, tail_per_s=tail/elapsed,
                        chain1=means[1], chain2=means[2], chain3=means[3], chain4=means[4],
                        flags=join(flags, ", ")); cols=:union)
        block = max(1, n ÷ 160)
        blocks = n ÷ block
        y = dropdims(mean(reshape(x[1:block*blocks, :], block, blocks, chains); dims=1); dims=1)
        panel = plot(block:block:block*blocks, y; title=name, titlefontsize=10,
                     linewidth=1.05, linealpha=0.84, color=[:royalblue :orangered :seagreen :darkorchid],
                     legend=false, xguide="Production sweep", guidefontsize=8,
                     tickfontsize=7, framestyle=:box)
        if !ismissing(exact)
            hline!(panel, [exact]; color=:black, linewidth=1.3, linestyle=:dash)
        end
        push!(panels, panel)
    end
    CSV.write(joinpath(folder, label * ".csv"), results)
    rows = cld(length(panels), 2)
    fig = plot(panels...; layout=(rows, 2), size=(1180, 235rows),
               plot_title=label * "   |   Four chains, consecutive block means",
               plot_titlefontsize=12)
    savefig(fig, joinpath(folder, label * ".png"))
    show(stdout, MIME"text/plain"(), select(results, :name, :mean, :exact, :mcse, :rhat,
                                      :bulk, :tail, :bulk_per_s, :flags); allcols=true)
    println()
    flush(stdout)
    return results
end

# A conditional mean is a ratio of two posterior expectations. The linearized
# statistic keeps the original time grid and the dependence between numerator
# and denominator. Report its MCSE, without treating missing draws as dates.
function conditional_estimate(name, numer, indicator)
    p = mean(indicator)
    p > 0 || error("No retained occurrences for $name")
    estimate = mean(numer) / p
    influence = (numer .- estimate .* indicator) ./ p
    se = Diagnostics.mcse(influence; kind=mean, maxlag=min(size(numer, 1) ÷ 2 - 1, 2000))
    println(name, " conditional mean ", estimate, " MCSE ", se, " occurrence ", p)
    return (; name, estimate, mcse=se, occurrence=p)
end
