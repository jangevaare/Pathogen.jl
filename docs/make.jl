using Documenter, Pathogen

include("notebooks.jl")
include("illustrations.jl")

function activities(source)
    asset(name) = joinpath(source, "assets", name)
    Illustrations.write_data(asset("figures.js"))
    # The same figures work inside the guide and in a single offline file.
    template = read(joinpath(@__DIR__, "presentation.html"), String)
    html = replace(template,
        "/*FIELD_GUIDE*/" => read(asset("field-guide.css"), String),
        "/*FIGURE_DATA*/" => read(asset("figures.js"), String),
        "/*ACTIVITIES*/" => read(asset("activities.js"), String))
    write(joinpath(source, "atlas.html"), html)
end

const pages = [
    "Home" => "index.md",
    "Getting started" => [
        "Two people, three visits" => "first-study.md",
        "Your first outbreak" => "start.md",
        "Choosing a model" => "decisions.md",
        "Running the examples" => "examples.md",
        "Changes in 0.6" => "migration.md",
    ],
    "Work through an analysis" => [
        "Repeated infections" => "sis.md",
        "Severity and delays" => "progression.md",
        "Who infected whom?" => "attribution.md",
        "Transmission networks" => "sir.md",
        "Dated sequences" => "phylo.md",
        "Daily onset counts" => "onsets.md",
        "Hagelloch measles" => "hagelloch.md",
        "Greenhouse inspections" => "tomato.md",
        "Reproduction over time" => "reproduction.md",
    ],
    "Working with data" => [
        "Check an SIR likelihood" => "likelihood.md",
        "Tests at visits" => "panels.md",
        "Household outbreak size" => "cokids.md",
        "Contact measurements" => "contacts.md",
        "Recorded outcomes" => "endpoints.md",
        "Which outbreaks get listed?" => "voyages.md",
        "Sequence reconstruction" => "reconstruction.md",
        "Multiple introductions" => "introductions.md",
        "Sources and licences" => "datasets.md",
    ],
    "Models" => [
        "States, rates and histories" => "histories.md",
        "Surveillance" => "surveillance.md",
        "Genes and ancestry" => "genetics.md",
        "Computing rates" => "computation.md",
    ],
    "Sampling" => [
        "From question to estimate" => "estimation.md",
        "Questions about an outbreak" => "questions.md",
        "Read a posterior distribution" => "posterior.md",
        "Choosing updates" => "choosing.md",
        "Sampler animations" => "sampling.md",
        "Checking the results" => "diagnostics.md",
        "Comparing transmission histories" => "transmission-pilots.md",
        "Genetic tempering" => "tempering.md",
        "Weighted histories" => "annealing.md",
        "Unobserved histories" => "trajectories.md",
        "Dates and links" => "operators.md",
        "Origins of the methods" => "sampler-history.md",
    ],
    "Figures" => [
        "Counts and states over time" => "plotting.md",
        "A figure for each question" => "gallery.md",
        "Model checks and sampling" => "diagnostic-plots.md",
        "Plotting methods" => "figure-api.md",
    ],
    "Reference" => [
        "Extend an analysis" => "extensions.md",
        "Glossary" => "glossary.md",
        "Julia API" => [
            "Find a name" => "api.md",
            "Models and histories" => "process-api.md",
            "Observations and sources" => "data-api.md",
            "Fitting and updates" => "fit-api.md",
            "Estimates and diagnostics" => "results-api.md",
        ],
    ],
]

# Assemble the pages in a temporary source tree. Local builds preserve
# notebook outputs and leave the checked-in documentation unchanged.
mktempdir(@__DIR__) do dir
    source = joinpath(dir, "src")
    cp(joinpath(@__DIR__, "src"), source)
    NotebookPages.build(source)
    activities(source)
    makedocs(;
        sitename = "Pathogen.jl",
        root = @__DIR__,
        source = relpath(source, @__DIR__),
        workdir = dirname(@__DIR__),
        modules = [Pathogen],
        checkdocs = :exports,
        # A source archive has no remote. The staged pages are rebuilt
        # from the checked-in manual and notebooks on every run.
        remotes = nothing,
        pages,
        format = Documenter.HTML(;
            prettyurls = false, edit_link = nothing, collapselevel = 2,
            repolink = "https://github.com/jangevaare/Pathogen.jl",
            # Index the Julia source in the worked notebooks as well
            # as narrative pages and public help. Keep a size warning.
            search_size_threshold_warn = 640 * 1024,
            assets = ["assets/field-guide.css", "assets/figures.js", "assets/activities.js"],
        ),
    )
end
