module NotebookPages

using Base64, JSON

const slugs = ("sis", "progression", "attribution", "sir", "phylo", "hagelloch", "tomato")

# Jupyter permits either a single string or an array of lines.
lines(x::String) = x
lines(xs) = join(xs)
attribute(s) = replace(s, '&' => "&amp;", '<' => "&lt;", '>' => "&gt;", '"' => "&quot;")

function notebook_text(text, slug)
    # Keep notebook links usable in the repository. The manual has one
    # page per example and a separate directory for downloadable files.
    text = replace(text, "](../../src/" => "](",
                    "](../../../test/interaction_oracle.jl)" => "](download/interaction_oracle.jl)")
    for other in slugs
        text = replace(text, "](../$other/$other.ipynb)" => "]($other.md)",
                       "](../$other/" => "](download/$other/")
    end
    text = replace(text, r"\]\([A-Za-z_]+\.jl\)" => m -> "](download/$slug/" * m[3:end])
    replace(text, r"\$[^\$\n]+\$" => m -> "``" * chop(m; head=1, tail=1) * "``")
end

function block(io, kind, body)
    isempty(strip(body)) && return
    println(io, "```", kind)
    println(io, rstrip(body))
    println(io, "```\n")
end

# Convert just the visible text of simple data frames into tables.
# Other representations use the saved plain text, never notebook HTML.
function dataframe(io, html)
    rows = Vector{String}[]
    for row in eachmatch(r"<tr\b[^>]*>(.*?)</tr>"s, html)
        values = [strip(replace(m.captures[1], r"<[^>]*>" => ""))
                  for m in eachmatch(r"<t[dh]\b[^>]*>(.*?)</t[dh]>"s, row.captures[1])]
        push!(rows, values)
    end
    length(rows) > 2 && !isempty(first(rows)) || return false
    all(length(x) == length(first(rows)) for x in rows) || return false
    # Only simple labels and numbers. Fall back to plain text for Markdown.
    any(occursin(r"[\n\r<>|`\[\]\\]", x) for row in rows for x in row) && return false
    println(io, "| ", join(first(rows)," | "), " |")
    println(io, "|", repeat(" --- |",length(first(rows))))
    for row in rows[2:end]
        println(io, "| ", join(row," | "), " |")
    end
    println(io)
    return true
end

function result(io, out, directory, name, alt, poster)
    kind = out["output_type"]
    kind == "error" && error("Saved error in $name")
    if kind == "stream"
        block(io, "text", lines(out["text"]))
        return poster
    end
    data = out["data"]
    if haskey(data, "image/png")
        isempty(alt) && error("Missing alternative text in $name")
        file = "figures/$name.png"
        write(joinpath(directory,file), base64decode(lines(data["image/png"])))
        println(io, "![$alt]($file)\n")
        return file
    elseif haskey(data, "image/gif")
        isempty(alt) && error("Missing alternative text in $name")
        isempty(poster) && error("An animation needs a still image in $name")
        file = "figures/$name.gif"
        write(joinpath(directory,file), base64decode(lines(data["image/gif"])))
        block(io, "@raw html", """
        <div class="pg-poster">
          <button type="button" hidden class="pg-gif" aria-pressed="false" data-movie="$file">Play animation</button>
          <img src="$poster" alt="$(attribute(alt))" loading="lazy">
          <noscript><a href="$file">Open animation</a></noscript>
        </div>""")
    elseif haskey(data, "text/html") && occursin("dataframe", lines(data["text/html"])) &&
           dataframe(io, lines(data["text/html"]))
        return poster
    elseif haskey(data, "text/plain")
        block(io, "text", replace(lines(data["text/plain"]), r"\e\[[0-9;]*m" => ""))
    end
    return poster
end

function render(directory, slug)
    file = "download/$slug/$slug.ipynb"
    notebook = JSON.parse(read(joinpath(directory,file),String))
    open(joinpath(directory, "$slug.md"), "w") do io
        poster = ""
        for (i,cell) in enumerate(notebook["cells"])
            text = lines(cell["source"])
            if cell["cell_type"] == "markdown"
                println(io, notebook_text(text,slug), "\n")
                if i == 1
                    println(io, "[Download the notebook]($file) · [Run it locally](examples.md)\n")
                    println(io, "```@contents\nPages = [\"$slug.md\"]\nDepth = 2\n```\n")
                end
            elseif cell["cell_type"] == "code"
                block(io,"julia",text)
                alt = get(cell["metadata"], "pathogen_alt", "")
                for (j,out) in enumerate(cell["outputs"])
                    poster = result(io,out,directory,"$slug-$i-$j",alt,poster)
                end
            end
        end
    end
end

# Keep source links usable in a checkout. In the published tree, a
# notebook link opens its readable page. The page links to the .ipynb.
function manual_links(text)
    for slug in slugs
        text = replace(text, "](../examples/$slug/$slug.ipynb)" => "]($slug.md)")
    end
    replace(text,
        "](../examples/" => "](download/",
        "](../../test/interaction_oracle.jl)" => "](download/interaction_oracle.jl)",
        "](../../benchmark/v06/verification.md)" => "](#Longer-runs-of-the-teaching-examples)",
        "](../presentation.html)" => "](atlas.html)")
end

function build(directory)
    for file in readdir(directory; join=true)
        endswith(file, ".md") && write(file, manual_links(read(file, String)))
    end
    # Keep the longer runs in the source report. Include the same table
    # in the offline manual without fitting any of the examples again.
    report = read(joinpath(@__DIR__, "..", "benchmark", "v06", "verification.md"), String)
    heading = "## Longer runs of the teaching examples"
    results = split(report, heading; limit=2)[2]
    results = replace(results, "](../../docs/lessons)" => "](#Pick-a-notebook)",
                              "](../../docs/src/datasets.md)" => "](datasets.md)")
    open(joinpath(directory, "examples.md"), "a") do page
        print(page, "\n", heading, results)
    end
    base = joinpath(@__DIR__,"examples")
    dest = joinpath(directory,"download")
    for (root, dirs, files) in walkdir(base)
        filter!(x -> !startswith(x,".") && x != "output", dirs)
        dir = mkpath(joinpath(dest,relpath(root,base)))
        for file in files
            occursin(r"\.(jl|ipynb|csv|txt|R)$",file) || continue
            cp(joinpath(root,file), joinpath(dir,file))
        end
    end
    cp(joinpath(@__DIR__,"..","test","interaction_oracle.jl"),joinpath(dest,"interaction_oracle.jl"))
    mkpath(joinpath(directory,"figures"))
    for slug in slugs
        render(directory,slug)
    end
end

end
