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
        @assert isempty(cell["outputs"]) && isnothing(cell["execution_count"]) "Clear $slug outputs"
        @assert !("skip-execution" in get(cell["metadata"], "tags", []))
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

1 <= length(ARGS) <= 2 || error("Usage: test/notebooks.jl <study> [figure-directory]")
slug = first(ARGS)
if slug == "--check"
    foreach(check_notebook, NotebookPages.slugs)
    length(ARGS) == 2 && check_figures(ARGS[2])
    exit()
end

using Pathogen
module Study end

function figure_recorder(directory)
    mkpath(directory)
    return function (cell, figure)
        haskey(cell["metadata"], "pathogen_alt") || return
        Study.CairoMakie.save(joinpath(directory, "$(cell["id"]).png"), figure; px_per_unit=1.5)
    end
end

slug in NotebookPages.slugs || error("Choose a notebook from $(NotebookPages.slugs)")
check_notebook(slug)
println("Julia ", VERSION, ", PATHOGEN_FULL_RUN=", get(ENV, "PATHOGEN_FULL_RUN", "false"))
record = length(ARGS) == 2 ? figure_recorder(ARGS[2]) : nothing
NotebookPages.run!(Study, slug; progress=true, record)
fit = Study.fit
plan = fit.plan
@assert plan.assessment.rounds > 0
@assert length(plan.starts) == length(fit.markov_chains)
println(slug, " applied ", plan.strategy, " (", plan.assessment.status, ")")
for table in (posterior_estimates(fit), move_diagnostics(fit))
    show(stdout, MIME"text/plain"(), table; allcols=true, allrows=true, truncate=0)
    println()
end
if slug in ("tomato", "hagelloch")
    for table in (plan.assessment.sampler.timing, Study.DataFrame(Study.checks))
        show(stdout, MIME"text/plain"(), table; allcols=true, allrows=true, truncate=0)
        println()
    end
    for chain in fit.markov_chains
        fresh = logtarget(fit, chain.current.state; components=true)
        @assert fresh.components ≈ chain.current.components
    end
end
