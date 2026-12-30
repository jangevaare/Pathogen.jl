# Run from the repository root with julia --project=docs test/notebooks.jl <study>.
using JSON
include("../docs/notebooks.jl")

function check_notebook(slug)
    book = NotebookPages.notebook(slug)
    @assert book["nbformat"] == 4 && book["nbformat_minor"] >= 5
    kernel = book["metadata"]["kernelspec"]
    @assert kernel["name"] == "pathogen" && kernel["language"] == "julia"
    cells = book["cells"]
    @assert first(cells)["cell_type"] == "markdown"
    @assert allunique(cell["id"] for cell in cells)
    @assert !any(endswith(".jl"), readdir(joinpath(NotebookPages.examples, slug)))
    for cell in cells
        @assert occursin(r"^[a-zA-Z0-9_-]{1,64}$", cell["id"])
        @assert cell["cell_type"] in ("markdown", "code")
        source = NotebookPages.lines(cell["source"])
        if cell["cell_type"] == "markdown"
            @assert !occursin("](../", source) "$slug links to a file outside the notebook"
            continue
        end
        @assert !occursin(r"\binclude\s*\(", source) "$slug must run without companion scripts"
        @assert !occursin(r"\brealizations\s*\(|\bexamples\s*=", source) "Use the full posterior in $slug"
        @assert isempty(cell["outputs"]) && isnothing(cell["execution_count"]) "Clear $slug outputs"
        @assert !("skip-execution" in get(cell["metadata"], "tags", []))
        if "data" in get(cell["metadata"], "tags", [])
            @assert cell["metadata"]["jupyter"]["source_hidden"]
        end
        if haskey(cell["metadata"], "pathogen_alt")
            @assert !isempty(strip(cell["metadata"]["pathogen_alt"])) "Describe $(cell["id"])"
        end
    end
    @assert any(cell -> !isempty(get(cell["metadata"], "pathogen_alt", "")), cells)
end

# CI executes a temporary copy with Jupyter. A cell can finish without
# an error and still suppress the intended figure with a semicolon.
function check_figures(path)
    for cell in JSON.parsefile(path)["cells"]
        haskey(cell["metadata"], "pathogen_alt") || continue
        png(output) = haskey(output, "data") && haskey(output["data"], "image/png")
        @assert any(png, cell["outputs"]) "No inline figure from $(cell["id"]) in $path"
    end
end

# Check the actual standalone pages produced by Documenter. Readers can
# inspect a full fit offline and download the unchanged, runnable source.
function check_pages()
    build = joinpath(@__DIR__, "..", "docs", "build")
    assets = joinpath(@__DIR__, "..", "docs", "src", "assets")
    for slug in NotebookPages.slugs
        page = read(joinpath(build, "$slug.html"), String)
        file = "download/$slug/$slug.ipynb"
        @assert occursin(file, page)
        data = count(c -> "data" in get(c["metadata"], "tags", []), NotebookPages.cells(slug))
        @assert count("<details class=\"pg-notebook-data\">", page) == data
        @assert read(joinpath(build, file)) == read(joinpath(NotebookPages.examples, slug, "$slug.ipynb"))
        figures = filter(name -> startswith(name, "$slug-") && endswith(name, ".png"),
                         readdir(assets))
        expected = [basename(NotebookPages.figure_path(cell)) for cell in NotebookPages.cells(slug)
                    if haskey(cell["metadata"], "pathogen_alt")]
        @assert !isempty(expected) && issetequal(figures, expected) "Check illustrations for $slug"
        for name in figures
            @assert occursin("assets/$name", page) "$name is no longer linked from $slug"
            @assert read(joinpath(build, "assets", name)) == read(joinpath(assets, name))
        end
    end
end

1 <= length(ARGS) <= 2 || error("Usage: test/notebooks.jl <study> [figure-directory] or --check or --check-pages")
slug = first(ARGS)
if slug == "--check-pages"
    check_pages()
    exit()
elseif slug == "--check"
    foreach(check_notebook, NotebookPages.slugs)
    length(ARGS) == 2 && check_figures(ARGS[2])
    exit()
end

using Pathogen
import MCMCDiagnosticTools as Diagnostics
module Study end

function figure_recorder(directory)
    mkpath(directory)
    return function (cell, figure)
        haskey(cell["metadata"], "pathogen_alt") || return
        Study.CairoMakie.save(joinpath(directory, "$(cell["id"]).png"), figure; px_per_unit=1.5)
    end
end

# Screen sampled source indicators with enough draws in both categories.
# Rare or mandatory links still enter the compatibility checks below.
function check_parents(parents)
    smallest, largest, tested = Inf, 0.0, 0
    for child in eachslice(parents; dims=3)
        for j in unique(child)
            frequency = count(==(j), child) / length(child)
            0.05 <= frequency <= 0.95 || continue
            rank = Diagnostics.ess_rhat(Float64.(child .== j); kind=:bulk)
            smallest = min(smallest, rank.ess)
            largest = max(largest, rank.rhat)
            tested += 1
        end
    end
    println(tested, " links sampled in 5% to 95% of networks, minimum bulk ESS ", smallest,
            ", maximum bulk R-hat ", largest)
    @assert tested > 0 && smallest >= 400 && largest < 1.01
end

# The staff study reports only three continuous rates in its notebook.
# Apply the same precision thresholds as in the other two full studies.
function onset_checks(answers)
    map(answers) do answer
        draws = answer.draws
        values = hcat([Float64.(draws.value[draws.chain .== c]) for c in unique(draws.chain)]...)
        rank = Diagnostics.ess_rhat(values; kind=:rank)
        (; question=answer.label, bulk_ess=rank.ess, tail_ess=Diagnostics.ess(values; kind=:tail),
           rank_rhat=rank.rhat)
    end
end

# Check all the dates and states as well as the questions in the pilot.
# Keep one trace per free date and case, never a copy of each history.
function check_roster(fit, checks, warmup, sweeps; full)
    reports = fit.problem.case_reports
    cases = findall(t -> t isa Real, reports.onsets)
    windows = fit.problem.constraints.windows
    slots = Dict((w.individual, w.transition) => j for (j, w) in enumerate(windows))
    # Read each person's window, including the uneven inspection gaps.
    onset_edge = isnothing(reports.latency) ? Symbol("S→I") : Symbol("E→I")
    midpoint = map(cases) do i
        w = windows[slots[(i, onset_edge)]]
        (w.lower + w.upper) / 2
    end
    chains = length(fit.markov_chains)
    dates = fill(NaN, sweeps, chains, length(windows))
    status = Array{Float64}(undef, sweeps, chains, length(cases))
    network = !isnothing(first(fit.markov_chains).current.sources)
    parents = network ? fill(Int16(-1), sweeps, chains, length(reports.onsets)) : nothing
    for (c, chain) in enumerate(fit.markov_chains)
        @assert chain.saved_sweeps == [0; (warmup + 1):(warmup + sweeps)]
        for i in (2, 1 + cld(sweeps, 2), sweeps + 1)
            draw = chain.draws[i]
            @assert logtarget(fit, draw.state; components=true).components ≈ draw.components
        end
        for (s, draw) in enumerate(Iterators.drop(chain.draws, 1))
            h = draw.history
            @assert length(h) == length(windows)
            for e in h
                dates[s, c, slots[(e.individual, e.transition)]] = e.time
            end
            for (j, i) in enumerate(cases)
                status[s, c, j] = state_at(h, i, midpoint[j]) === :I
            end
            @assert network == !isnothing(draw.sources)
            network || continue
            @assert length(draw.sources) == length(cases)
            for link in draw.sources
                i = link.child.individual
                @assert parents[s, c, i] == -1
                j = isnothing(link.source) ? 0 : link.source.individual
                parents[s, c, i] = j
                iszero(j) && continue
                t = only(acquisitions(h, i)).time
                @assert i != j && state_at(h, j, t; side=:left) === :I
            end
            @assert all(i -> parents[s, c, i] >= 0, cases)
        end
    end
    for (j, w) in enumerate(windows)
        @assert all(x -> w.lower <= x <= w.upper, view(dates, :, :, j))
    end
    if !isnothing(reports.latency)
        lo, hi = reports.latency
        for i in cases
            infection = view(dates, :, :, slots[(i, Symbol("S→E"))])
            onset = view(dates, :, :, slots[(i, Symbol("E→I"))])
            @assert all(x -> lo <= x <= hi, onset .- infection)
        end
    end
    println("Verified ", length(dates), " event times in their report windows")
    full || return
    network && check_parents(parents)
    date_stats = [Diagnostics.ess_rhat(x) for x in eachslice(dates; dims=3)]
    state_stats = [Diagnostics.ess_rhat(x; kind=:bulk) for x in eachslice(status; dims=3)]
    tail = minimum(x -> Diagnostics.ess(x; kind=:tail), eachslice(dates; dims=3))
    for (name, rows) in (("event dates", date_stats), ("midpoint states", state_stats))
        println(length(rows), " ", name, ", minimum bulk ESS ", minimum(r -> r.ess, rows),
                ", maximum rank R-hat ", maximum(r -> r.rhat, rows))
        @assert all(r -> r.ess >= 400 && r.rhat < 1.01, rows)
    end
    println("Minimum tail ESS for dates ", tail)
    @assert tail >= 400
    @assert all(r -> r.bulk_ess >= 400 && r.rank_rhat < 1.01 &&
                (ismissing(r.tail_ess) || r.tail_ess >= 400), checks)
end

slug in NotebookPages.slugs || error("Choose a notebook from $(NotebookPages.slugs)")
check_notebook(slug)
println("Julia ", VERSION, ", threads=", Threads.nthreads(),
        ", PATHOGEN_FULL_RUN=", get(ENV, "PATHOGEN_FULL_RUN", "false"))
record = length(ARGS) == 2 ? figure_recorder(ARGS[2]) : nothing
NotebookPages.run!(Study, slug; progress=true, record)
fit = Study.fit
plan = fit.plan
@assert plan.assessment.rounds > 0
@assert length(plan.starts) == length(fit.markov_chains)
println(slug, " applied ", plan.strategy, " (", plan.assessment.status, ")")
roster = slug in ("onsets", "tomato", "hagelloch")
for table in (posterior_estimates(fit), move_diagnostics(fit; include_walks=roster))
    show(stdout, MIME"text/plain"(), table; allcols=true, allrows=true, truncate=0)
    println()
end
if roster
    @assert Study.threaded == (Study.full && Threads.nthreads() > 1)
    @assert [answer.estimator for answer in Study.answers] == plan.estimators
    pilot = plan.assessment.sampler
    @assert pilot.threaded == Study.threaded
    @assert pilot.timing.rate_passes == pilot.rate_passes[pilot.timing.schedule_id]
    @assert all(iszero, pilot.timing.untouched_dates)
    if pilot.ranked
        selected = unique(row.schedule_id for row in eachrow(pilot.comparisons)
                          if row.candidate == pilot.selected)
        @assert last(plan.moves).passes == pilot.rate_passes[only(selected)]
    end
    checks = slug == "onsets" ? onset_checks(Study.answers) : Study.checks
    for table in (pilot.timing, Study.DataFrame(checks))
        show(stdout, MIME"text/plain"(), table; allcols=true, allrows=true, truncate=0)
        println()
    end
    check_roster(fit, checks, Study.warmup, Study.sweeps; full=Study.full)
end
