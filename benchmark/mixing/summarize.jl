using Pathogen, Statistics, CSV, TOML, LinearAlgebra
import MCMCDiagnosticTools, FFTW

function run_info(folder)
    strip(read(joinpath(folder, "status.txt"), String)) == "complete" ||
        error("Incomplete run at $folder")
    settings = TOML.parsefile(joinpath(folder, "settings.toml"))
    seeds, warmup = settings["seeds"], settings["warmup"]
    read_table(file) = CSV.read(joinpath(folder, "$file.csv"), DataFrame)
    times = [read_table("time-$seed") for seed in seeds]
    time(phase) = sum(t -> sum(t.seconds[t.phase .== phase]), times)
    chunks = [read_table("chunks-$seed") for seed in seeds]
    sweeps = first(chunks).sweep
    @assert all(c -> c.sweep == sweeps, chunks)
    @assert all(diff(sweeps) .> 0) && last(sweeps) == settings["total"]
    @assert warmup == 0 || warmup in sweeps
    @assert all(c -> all(t -> isfinite(t) && t > 0, c.seconds), chunks)
    keep = sweeps .> warmup
    costs = cumsum(sum(c -> c.seconds[keep], chunks))
    @assert all(diff(costs) .> 0)
    @assert last(costs) <= time("sampling") + 1e-6
    return (; folder, name=basename(folder), settings, seeds, warmup,
             initialization=time("initialization"), warmup_time=time("warmup"),
             sampling=time("sampling"), ends=sweeps[keep], costs)
end

function read_draws(run; first=1, last=run.settings["total"])
    schema = CSV.read(joinpath(run.folder, "schema.csv"), DataFrame)
    names = String.(schema.quantity)
    roles = Symbol.(schema.role)
    values = map(run.seeds) do seed
        draws = CSV.read(joinpath(run.folder, "draws-$seed.csv"), DataFrame)
        @assert draws.sweep == 1:run.settings["total"]
        Matrix{Union{Missing, Float64}}(draws[first:last, names])
    end
    return (; names, roles, chains=collect(eachindex(values)),
             sweeps=fill(first:last, length(values)), values)
end

function table(run, stop, seconds, comparison, series=nothing)
    d = if series === nothing
        read_draws(run; first=run.warmup+1, last=stop)
    else
        # Exploratory order and edge indicators begin at the first retained
        # sweep. Use exactly the same measured prefixes as the other panels.
        retained = series[run.folder]
        retained.chains == run.seeds || error("Expected the original chain seeds in order")
        length(retained.sweeps) == length(run.seeds) == length(retained.values) &&
            all(x -> x == (run.warmup+1):run.settings["total"], retained.sweeps) &&
            all(x -> size(x,1) == run.settings["total"]-run.warmup, retained.values) ||
            error("The supplied series must cover every retained sweep")
        n = stop - run.warmup
        merge(retained, (; sweeps=[r[1:n] for r in retained.sweeps],
                         values=[view(v,1:n,:) for v in retained.values]))
    end
    diag = diagnostics(d; autocov_method=MCMCDiagnosticTools.FFTAutocovMethod())
    insertcols!(diag, 1, :variant => run.name, :comparison => comparison,
                :per_chain => stop-run.warmup, :seconds => seconds)
    wall = run.initialization + run.warmup_time + seconds
    diag.initialization_seconds .= run.initialization
    diag.warmup_seconds .= run.warmup_time
    diag.total_seconds .= wall
    diag.bulk_per_second = diag.ess_bulk ./ seconds
    diag.tail_per_second = diag.ess_tail ./ seconds
    diag.bulk_per_total_second = diag.ess_bulk ./ wall
    diag.tail_per_total_second = diag.ess_tail ./ wall
    # Report cross-chain spread as well as pooled intervals for stuck fits.
    function limits(i)
        means = Float64[]
        for x in d.values
            values = [v for v in skipmissing(view(x, :, i)) if isfinite(v)]
            isempty(values) || push!(means, mean(values))
        end
        return isempty(means) ? (missing, missing) : extrema(means)
    end
    spread = limits.(eachindex(d.names))
    diag.lowest_chain_mean = first.(spread)
    diag.highest_chain_mean = last.(spread)
    return diag
end

# Use the time spent by the whole set of serial chains, including all four
# warmups and initializations only for the total-fit comparison. A prefix
# must end on a measured chunk boundary at the same sweep in every chain.
function budget_prefixes(runs; include_setup=false)
    costs = [include_setup ? (r.initialization + r.warmup_time) .+ r.costs : r.costs for r in runs]
    cap = minimum(last, costs)
    return cap, [searchsortedlast(cost, cap) for cost in costs]
end

function paired_runs(folders)
    isempty(folders) && error("Provide at least one run directory")
    FFTW.set_num_threads(1)
    BLAS.set_num_threads(1)
    runs = run_info.(folders)
    # All variants get the same number of completed sweeps per chain.
    same_runs = (:seeds, :warmup)
    for run in runs[2:end]
        @assert all(k -> getproperty(run,k) == getproperty(first(runs),k), same_runs)
        @assert all(k -> run.settings[k] == first(runs).settings[k], ("model", "total", "attempts"))
        for file in ("schema.csv", ["initial-$seed.csv" for seed in run.seeds]...)
            read(joinpath(run.folder, file)) == read(joinpath(first(runs).folder, file)) ||
                error("Different schemas or starting values in $file for $(run.name)")
        end
        for seed in run.seeds
            a, b = (joinpath(d.folder, "start-$seed.sha256") for d in (run, first(runs)))
            if isfile(a) && isfile(b)
                read(a) == read(b) || error("Input or starting stream mismatch for seed $seed")
            elseif isfile(a) || isfile(b)
                @warn "Comparing to a run with scalar starting records only" seed
            end
        end
    end
    return runs
end

function compare(folders; matched=true, series=nothing)
    runs = paired_runs(folders)
    results = [table(run, last(run.ends), run.sampling, "equal_sweeps", series) for run in runs]
    matched || return reduce(vcat, results)
    for (label, setup) in (("production_cap",false), ("fit_cap",true))
        cap, stops = budget_prefixes(runs; include_setup=setup)
        if any(iszero, stops)
            @warn "The shortest budget cannot fit all variants. Skipping this cap." label cap
            continue
        end
        for (run, k) in zip(runs, stops)
            push!(results, table(run, run.ends[k], run.costs[k], label, series))
        end
    end
    return reduce(vcat, results)
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 2 || error("Expected OUTPUT.csv RUN_DIRECTORY...")
    CSV.write(ARGS[1], compare(ARGS[2:end]))
end
