# julia --project=docs benchmark/portable_inputs.jl OUTPUT [REFERENCE]
# Run from the package root. For Julia before 1.13, use an environment
# containing this checkout and StableRNGs instead of the examples project.
module PortableInputs

using Pathogen, StableRNGs
include("../examples/SIS Simulation and Inference/sis_visits.jl")

const files = ("inputs.tsv", "jumps.tsv")

function generate_inputs(directory)
    # Check the public example with a stream supplied separately for the data.
    # These 100 sweeps exercise the API. We never compare the fitted draws.
    demo = sis_visits(StableRNG(601); data_rng=StableRNG(618), sweeps=100, warmup=25)
    T = log(4.0)
    graph = DiseaseGraph(:SIS)
    pop = Population(DataFrame(id=[1, 2]))
    rates = (acquire=SourceRates(0.5, [0.0 1.0; 1.0 0.0]), recover=0.5)
    model(kind) = EpidemicModel(kind, graph, pop, [:S, :S], (0, T), rates)
    conventional, joint = model(ContinuousTimeILM), model(TNILM)
    law = VisitSchedule([(1, T/3), (1, 2T/3), (1, T), (2, T/3), (2, T)];
                        missed=[false, true, false, false, false], sensitivity=0.8, specificity=0.9)
    open(joinpath(directory, files[1]), "w") do inputs
        open(joinpath(directory, files[2]), "w") do jumps
            println(inputs, "seed\tvisits\tcount\tepidemic\tobservation\tsource")
            println(jumps, "seed\tid\tperson\ttransition\ttime\tparent\tparent_id")
            for seed in 618:681
                stream = StableRNG(seed)
                sim = simulate!(stream, Simulation(conventional))
                obs = observe(stream, sim, law)
                path = sim.history
                if seed == 618
                    @assert isequal(obs.data, demo.observations.data)
                    known = collect(events_for(path, 2))
                    for fit in (demo.interaction, demo.alternative)
                        for chain in fit.markov_chains
                            @assert collect(events_for(chain.current.history, 2)) == known
                            @assert sum(replay(fit, chain.current)) ≈ sum(chain.current.score)
                        end
                    end
                end
                links = sample_sources(StableRNG(seed + 10000), conventional, path)
                a = replay(conventional, path; law=law, data=obs.data)
                b = replay(joint, path; law=law, data=obs.data, sources=links)
                @assert a.epidemic == b.epidemic && a.observation == b.observation
                @assert isfinite(sum(b)) && sum(a) + b.source ≈ sum(b)
                visits = join(ismissing(x) ? "." : x ? "+" : "-" for x in obs.data)
                println(inputs, join((seed, visits, length(path), a.epidemic, a.observation, b.source), '\t'))
                for e in path
                    # External parents have ID zero. Recoveries have no parent.
                    parent, id = -1, -1
                    if e.transition == :acquire
                        link = first(l for l in links if l.child.id == e.id)
                        parent, id = link.source === nothing ? (0, 0) : (link.source.individual, link.source.id)
                    end
                    println(jumps, join((seed, e.id, e.individual, e.transition, e.time, parent, id), '\t'))
                end
            end
        end
    end
    println("Julia ", VERSION, " with StableRNGs at ", pathof(StableRNGs))
    println("64 simulated inputs checked against both replays")
end

function compare_file(directory, reference, name)
    rows = readlines(joinpath(directory, name))
    previous = readlines(joinpath(reference, name))
    length(rows) == length(previous) || error("Row count changed in $name")
    first(rows) == first(previous) || error("Column names changed in $name")
    names = split(first(rows), '\t')
    for k in 2:length(rows)
        a, b = split(rows[k], '\t'), split(previous[k], '\t')
        length(a) == length(b) == length(names) || error("Incomplete row $k of $name")
        for i in eachindex(names)
            if names[i] in ("time", "epidemic", "observation", "source")
                x, y = parse(Float64, a[i]), parse(Float64, b[i])
                isfinite(x) && isfinite(y) && isapprox(x, y; rtol=1e-12, atol=1e-12) && continue
            elseif a[i] == b[i]
                continue
            end
            error("$(names[i]) changed on row $k of $name from $(b[i]) to $(a[i])")
        end
    end
end

function main(args)
    length(args) in (1, 2) || throw(ArgumentError("Supply OUTPUT and optionally REFERENCE"))
    directory = abspath(first(args))
    mkpath(directory)
    if length(args) == 2
        reference = realpath(args[2])
        realpath(directory) == reference && throw(ArgumentError("Use a separate reference directory"))
    end
    generate_inputs(directory)
    if length(args) == 2
        for name in files
            compare_file(directory, reference, name)
        end
        println("Inputs, assignments and scores agree with ", reference)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end

end
