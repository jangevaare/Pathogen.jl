# Run from the repository root with julia --project=docs test/notebooks.jl <study>.
include("../docs/notebooks.jl")

function check_notebook(slug)
    book = NotebookPages.notebook(slug)
    @assert book["nbformat"] == 4 && book["nbformat_minor"] >= 5
    kernel = book["metadata"]["kernelspec"]
    @assert kernel["name"] == "pathogen" && kernel["language"] == "julia"
    cells = book["cells"]
    @assert first(cells)["cell_type"] == "markdown"
    @assert allunique(cell["id"] for cell in cells)
    for cell in cells
        @assert occursin(r"^[a-zA-Z0-9_-]{1,64}$", cell["id"])
        @assert cell["cell_type"] in ("markdown", "code")
        cell["cell_type"] == "code" || continue
        source = NotebookPages.lines(cell["source"])
        @assert !occursin(r"\binclude\s*\(", source) "$slug must run without companion scripts"
        @assert isempty(cell["outputs"]) && isnothing(cell["execution_count"]) "Clear $slug outputs"
        @assert !("skip-execution" in get(cell["metadata"], "tags", []))
    end
    @assert any(cell -> !isempty(get(cell["metadata"], "pathogen_alt", "")), cells)
end

slug = only(ARGS)
if slug == "--check"
    foreach(check_notebook, NotebookPages.slugs)
    exit()
end

using Pathogen
module Study end

slug in NotebookPages.slugs || error("Choose a notebook from $(NotebookPages.slugs)")
println("Julia ", VERSION, ", PATHOGEN_FULL_RUN=", get(ENV, "PATHOGEN_FULL_RUN", "false"))
NotebookPages.run!(Study, slug; progress=true)
fit = Study.fit
plan = fit.plan
@assert plan.assessment.rounds > 0
@assert length(plan.starts) == length(fit.markov_chains)
println(slug, " applied ", plan.strategy, " (", plan.assessment.status, ")")
for table in (posterior_estimates(fit), move_diagnostics(fit))
    show(stdout, MIME"text/plain"(), table; allcols=true, allrows=true, truncate=0)
    println()
end
