# Run one study in a fresh Julia 1.13 process with --project=docs.
# The lesson is the source of its data, pilot, production settings and seeds.
using Pathogen, DataFrames, Statistics, LinearAlgebra, Pkg, InteractiveUtils

const lesson = only(ARGS)
lesson in ("sis", "attribution", "progression", "sir", "phylo", "tomato", "hagelloch") ||
    error("Choose one of the seven teaching studies")
const full_run = get(ENV, "PATHOGEN_FULL_RUN", "false") == "true"
const directory = joinpath(@__DIR__, "..", "..", "docs")
versioninfo()
println("BLAS threads ", BLAS.get_num_threads(), ", full study ", full_run)
Pkg.status(; mode=Pkg.PKGMODE_MANIFEST)

# Keep each example's variables in a separate module. The helper files
# live beside the notebook, which is also its working directory in Jupyter.
module Lesson
include_helper(path) = Base.include(@__MODULE__, abspath(path))
end

function run_lesson(name)
    path = joinpath(directory, "lessons", name * ".jl")
    source = read(path, String)
    # Figure cells in the optional extension reuse these fitted chains.
    # A change to a caption should never change what is measured here.
    code = first(split(source, "# %% code |"; limit=2))
    cd(joinpath(directory, "examples", name)) do
        Base.include_string(Lesson, replace(code, r"(?m)^include\(" => "include_helper("), path)
    end
end

function report(label, fit)
    plan = fit.plan
    assessment = plan.assessment
    @assert assessment.rounds > 0
    @assert assessment.status in (:ranked, :assessed, :inconclusive)
    @assert length(plan.starts) == length(fit.markov_chains)
    println("Study ", label, " applied ", plan.strategy, " (", assessment.status,
            "), estimators ", plan.estimators, ", rounds ", assessment.rounds)
    println("Analysis ", plan.problem.analysis_id, ", saved fit bytes ", Base.summarysize(fit))
    show(stdout, "text/plain", posterior_estimates(fit); allcols=true, allrows=true, truncate=0)
    println()
    show(stdout, "text/plain", move_diagnostics(fit); allcols=true, allrows=true, truncate=0)
    println()
    if label in ("tomato", "hagelloch")
        # Compare the same child's or plant's first date across chains.
        # Summaries for the entire roster are in the pilot coverage table.
        person = first(acquisitions(first(fit.markov_chains).current.history)).individual
        rows = history_draws(fit, person)
        for chain in groupby(rows, :chain)
            println((; person, chain=first(chain.chain), first_date=first(chain.first_time),
                     unique_dates=length(unique(chain.first_time)),
                     date_and_scale=cor(Float64.(chain.first_time), chain.scale),
                     scale_and_exponent=cor(chain.scale, chain.exponent)))
        end
    end
    flush(stdout)
end

timing = @timed run_lesson(lesson)
println("Study time including first use ", timing.time, " s, compilation ", timing.compile_time,
        " s, allocated ", timing.bytes, " bytes, GC ", timing.gctime, " s")
report(lesson, Lesson.fit)
lesson == "attribution" && report("attribution without retained links", Lesson.study.marginal)
lesson == "progression" && report("fixed ascertainment", Lesson.analysis.fixed)
