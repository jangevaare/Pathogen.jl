# Run with the examples project. See validation.md for commands.
module RecurrentSources

using Pathogen, CSV, DataFrames
include("validation.jl")
using .HistoryValidation: assess, interaction_oracle, sis_fit, run_directory, u, T, seed

# The known trajectory B has one acquisition (ID 1). A can acquire zero,
# one or many times. The target is the ordered chain A1 -> B1 -> A2, even
# if A has more episodes later. No averaging across draws occurs here.
function statistics(draw, model)
    h = draw.history
    a = [Episode(1, e.id) for e in acquisitions(h, 1)]
    b = Episode(2, 1)
    if draw.sources === nothing
        weights = source_probabilities(model, h, draw.parameters)
        # The two conditional draws are independent given the whole path.
        # This product would be incorrect after averaging over histories.
        to_b = 1 - get(weights[b], nothing, 0.0)
        path = length(a) < 2 ? 0.0 :
            get(weights[b], a[1], 0.0) * get(weights[a[2]], b, 0.0)
    else
        links = draw.sources
        to_b = any(x -> x.child == b && x.source !== nothing, links)
        path = length(a) >= 2 && EpisodeLink(b, a[1]) in links && EpisodeLink(a[2], b) in links
    end
    return (!isempty(a), state_at(h, 1, T) == :I, Float64(to_b), Float64(path))
end

function series(fit, rows)
    values = [statistics(c.draws[i], fit.problem.model) for i in rows, c in fit.markov_chains]
    return ["Acquired" => first.(values), "Infectious" => getindex.(values, 2),
            "A infected B" => getindex.(values, 3), "A1 to B1 to A2" => last.(values)]
end

function run_method(label, family, moves, warm, n)
    build() = first(sis_fit(:interaction, family))
    dry = @elapsed begin
        trial = build()
        iterate!(trial, 20; moves)
        series(trial, 2:21)
    end
    initialization = @elapsed fit = build()
    warmup = @elapsed iterate!(fit, warm; moves)
    GC.gc()
    production = @elapsed iterate!(fit, n; moves)
    extraction = @elapsed x = series(fit, warm+2:warm+n+1)
    for c in fit.markov_chains, d in c.draws[1:100:end]
        @assert (d.sources === nothing) == (family == ContinuousTimeILM)
        @assert sum(replay(fit, d)) ≈ sum(d.score)
    end
    bytes = Base.summarysize(fit)
    timing = (; label, dry, initialization, warm, warmup, n, production, extraction, bytes)
    println(timing)
    flush(stdout)
    return (; x, timing, elapsed=production + extraction)
end

function main()
    folder = run_directory("recurrent source validation")
    pilot = get(ENV, "PATHOGEN_PILOT", "false") == "true"
    warm, n = pilot ? (100, 500) : (1000, 50_000)
    println("Seed ", seed, ", known acquisition at ", u, ", warmup ", warm, ", production ", n)
    exact = interaction_oracle(u, 0.8)
    reference = Dict("Acquired" => exact.acquired, "Infectious" => exact.infectious,
                     "A infected B" => exact.to_other, "A1 to B1 to A2" => exact.return_chain)
    methods = (("retrospective", ContinuousTimeILM, (WholePath(),)),
               ("temporary", ContinuousTimeILM, (WholePath(), WithSources(ShiftTime(0.25)))),
               ("retained", TNILM, (WholePath(), ShiftTime(0.25))))
    runs = [run_method(label, family, moves, warm, n) for (label, family, moves) in methods]
    # Charge each fit for extracting the requested source summaries. Use a
    # common wall-time budget based on the measured cost per production draw.
    budget = minimum(r.elapsed for r in runs)
    timings = DataFrame()
    for r in runs
        matched = min(n, round(Int, n * budget / r.elapsed))
        label = r.timing.label
        assess(folder, label, r.x, r.elapsed; pilot, reference)
        x = [name => values[1:matched, :] for (name, values) in r.x]
        assess(folder, label * "-matched", x, r.elapsed * matched / n; pilot, reference)
        push!(timings, merge(r.timing, (; matched, budget)); cols=:union)
    end
    CSV.write(joinpath(folder, "recurrent-times.csv"), timings)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
end
