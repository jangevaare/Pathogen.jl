module NotebookPages

using JSON, REPL

const slugs = ("sis", "progression", "attribution", "sir", "phylo", "onsets", "hagelloch", "tomato")
const examples = joinpath(@__DIR__, "examples")

notebook(slug) = JSON.parsefile(joinpath(examples, slug, "$slug.ipynb"))
cells(slug) = notebook(slug)["cells"]

# Jupyter permits either a single string or an array of lines.
lines(x::AbstractString) = x
lines(xs) = join(xs)

# A Julia process can replay the same cells as IJulia. The manual's
# illustrations select only the independent calculation they need.
function run!(target::Module, slug, select=Returns(true); progress=false, record=nothing)
    for (i, cell) in enumerate(cells(slug))
        cell["cell_type"] == "code" && select(cell) || continue
        source = lines(cell["source"])
        label = "$slug.ipynb cell $i ($(cell["id"]))"
        if progress
            println(label, "  ", first(split(source, '\n'; limit=2)))
            flush(stdout)
        end
        value = Base.include_string(REPL.softscope, target, source, label)
        # A preceding cell may have just loaded the plotting backend.
        isnothing(record) || Base.invokelatest(record, cell, value)
    end
    return target
end

# Published pages sit together, with downloads in a separate directory.
function manual_links(text)
    for slug in slugs
        text = replace(text, "](../examples/$slug/$slug.ipynb)" => "]($slug.md)")
    end
    replace(text,
        "](../examples/" => "](download/",
        "](../../test/interaction_oracle.jl)" => "](download/interaction_oracle.jl)",
        "](../presentation.html)" => "](atlas.html)")
end

function notebook_text(text)
    replace(text, r"\$[^\$\n]+\$" => m -> "``" * chop(m; head=1, tail=1) * "``")
end

figure_path(cell) = "assets/$(cell["id"]).png"

function code(io, directory, cell)
    source = rstrip(lines(cell["source"]))
    metadata = cell["metadata"]
    if "data" in get(metadata, "tags", [])
        escaped = replace(source, '&' => "&amp;", '<' => "&lt;", '>' => "&gt;")
        println(io, "```@raw html")
        println(io, """<details class="pg-notebook-data"><summary>Show the data embedded in the notebook</summary>""")
        println(io, """<pre tabindex="0" role="region" aria-label="Embedded Julia data cell"><code>""",
                escaped, "</code></pre></details>")
    else
        println(io, "```julia")
        println(io, source)
    end
    println(io, "```\n")

    # Only explicitly published full-run figures belong in the manual.
    # Local kernel output can include diagnostic runs on subsets.
    figure = figure_path(cell)
    if isfile(joinpath(directory, figure))
        alt = metadata["pathogen_alt"]
        println(io, "![$alt]($figure)\n")
    end
end

function render(directory, slug)
    file = "download/$slug/$slug.ipynb"
    content = cells(slug)
    illustrated = any(cell -> isfile(joinpath(directory, figure_path(cell))), content)
    open(joinpath(directory, "$slug.md"), "w") do io
        for (i, cell) in enumerate(content)
            if cell["cell_type"] == "markdown"
                println(io, notebook_text(lines(cell["source"])), "\n")
                if i == 1
                    println(io, "[Download the notebook]($file) · [Run it locally](examples.md)\n")
                    illustrated && println(io, "The figures on this page come from a full run with `PATHOGEN_FULL_RUN=true`.\n")
                    println(io, "```@contents\nPages = [\"$slug.md\"]\nDepth = 2\n```\n")
                end
            elseif cell["cell_type"] == "code"
                code(io, directory, cell)
            end
        end
    end
end

function build(directory)
    for file in readdir(directory; join=true)
        endswith(file, ".md") && write(file, manual_links(read(file, String)))
    end
    dest = joinpath(directory, "download")
    for (root, dirs, files) in walkdir(examples)
        filter!(x -> !startswith(x, ".") && x != "output", dirs)
        dir = mkpath(joinpath(dest, relpath(root, examples)))
        for file in files
            occursin(r"\.(jl|ipynb|csv|txt)$", file) || continue
            cp(joinpath(root, file), joinpath(dir, file))
        end
    end
    cp(joinpath(@__DIR__, "..", "test", "interaction_oracle.jl"), joinpath(dest, "interaction_oracle.jl"))
    for slug in slugs
        render(directory, slug)
    end
end

end
