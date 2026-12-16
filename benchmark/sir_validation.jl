# Repeat the SIR notebook's non-genetic case-order check using the merged
# sampler. Use the examples environment. See validation.md for commands.
module SIRValidation

using Pathogen, Random, Distances
include("diagnostics.jl")

# These inputs, the simulation seed and the four initialization streams
# are the ones used in the SIR TN-ILM notebook.
function fixture()
    rng = MersenneTwister(11235)
    n = 100
    risks = DataFrame(x=rand(rng, Uniform(0, 15), n),
                      y=rand(rng, Uniform(0, 30), n),
                      riskfactor1=rand(rng, Gamma(), n))
    points = eachrow(Matrix(select(risks, :x, :y)))
    pop = Population(risks, [euclidean(a, b) for a in points, b in points])
    external(p, pop, i) = p[1]
    unit(p, pop, i) = 1.0
    contact(p, pop, i, j) = pop.distances[j, i]^(-p[1])
    removal(p, pop, i) = p[1] * pop.risks[i, :riskfactor1]
    rf = RiskFunctions{SIR}(external, unit, contact, unit, removal)
    params = RiskParameters{SIR}([0.0001], Float64[], [4.0], Float64[], [0.1])
    initial = [State_I; fill(State_S, n - 1)]
    sim = Simulation(pop, initial, rf, params)
    simulate!(rng, sim; tmax=200.0)
    obs = observe(rng, sim, Uniform(0, 2.5), Uniform(0.5, 2.5); force=true)
    priors = RiskPriors{SIR}([Exponential(0.0001)], UnivariateDistribution[],
                             [Uniform(1, 7)], UnivariateDistribution[], [Uniform(0, 1)])
    fit = MCMC(obs, EventExtents{SIR}(5.0, 5.0), pop, initial, rf, priors)
    streams = [copy(rng), MersenneTwister.(11236:11238)...]
    return fit, streams
end

function initialize!(fit, streams, attempts)
    for rng in streams
        start!(rng, fit; attempts)
    end
    @assert length(fit.markov_chains) == length(streams)
end

function sweeps!(fit, streams, n, warm, dates)
    for (rng, c) in zip(streams, fit.markov_chains)
        iterate!(rng, c, fit, n, dates; adapt_until=warm, progress=false)
    end
end

function series(fit, retained)
    cases = findall(isfinite, fit.event_observations.infection)
    recovered = filter(j -> isfinite(fit.event_observations.removal[j]), cases)
    grid(f) = [Float64(f(c, k)) for k in retained, c in fit.markov_chains]
    x = [
        "Outside hazard" => grid((c, k) -> c.risk_parameters[k].sparks[1]),
        "Distance exponent" => grid((c, k) -> c.risk_parameters[k].infectivity[1]),
        "Removal coefficient" => grid((c, k) -> c.risk_parameters[k].removal[1]),
        "Mean duration" => grid((c, k) -> mean(c.events[k].removal[j] - c.events[k].infection[j]
                                             for j in recovered)),
        "Mean infection time" => grid((c, k) -> mean(view(c.events[k].infection, cases))),
        "Time of 22" => grid((c, k) -> c.events[k].infection[22]),
        "Time of 22 minus 83" => grid((c, k) -> c.events[k].infection[22] - c.events[k].infection[83]),
        "22 first" => grid((c, k) -> c.events[k].infection[22] < c.events[k].infection[83]),
        "22 infected 83" => grid((c, k) -> c.transmission_network[k].internal[22, 83]),
        "83 infected 22" => grid((c, k) -> c.transmission_network[k].internal[83, 22])]
    date_rhat = [Diagnostics.rhat(grid((c, k) -> c.events[k].infection[j])) for j in cases]
    return x, DataFrame(person=cases, rhat=date_rhat)
end

function compare(folder, initial, seeds, label, dates, warm, n)
    fit, streams = deepcopy(initial), deepcopy(seeds)
    warmup = @elapsed sweeps!(fit, streams, warm, warm, dates)
    frozen = [copy(c.adapted_Σrp) for c in fit.markov_chains]
    GC.gc()
    production = @elapsed sweeps!(fit, streams, n, warm, dates)
    println(label, " warmup ", warmup, " s, production ", production, " s, ",
            n, " sweep(s) per chain, retained bytes ", Base.summarysize(fit))
    for (i, c) in enumerate(fit.markov_chains)
        @assert frozen[i] == c.adapted_Σrp
        for k in unique([1; collect(warm+1:100:warm+n+1); warm+n+1])
            @assert c.log_posterior[k] ≈ sum(replay(fit, c, k))
        end
    end
    x, dates_summary = series(fit, warm+2:warm+n+1)
    CSV.write(joinpath(folder, label * "-dates.csv"), dates_summary)
    println(label, " dates ", size(dates_summary, 1), ", Rhat > 1.01 ",
            count(>(1.01), dates_summary.rhat), ", max Rhat ", maximum(dates_summary.rhat))
    return (; label, x, warmup, production, n)
end

function main()
    folder = run_directory("SIR order and source comparison")
    pilot = get(ENV, "PATHOGEN_PILOT", "false") == "true"
    attempts, warm = pilot ? (500, 100) : (5000, 2000)
    linked = SIRTimeGibbs(link_rate=1.0)
    reversal = SIRTimeGibbs(link_rate=1.0, reversals=100)
    dry = @elapsed begin
        practice, streams = fixture()
        initialize!(practice, streams, 50)
        for move in (linked, reversal)
            sweeps!(practice, streams, 5, 10, move)
        end
    end
    fit, seeds = fixture()
    initialization = @elapsed initialize!(fit, seeds, attempts)
    println("Compile and dry run ", dry, " s, initialization ", initialization,
            " s, attempts ", attempts, ", warmup ", warm)
    println("Initial time differences for 22 minus 83 ",
            [c.events[1].infection[22] - c.events[1].infection[83] for c in fit.markov_chains])
    flush(stdout)
    # The pilot informs run lengths. The 8,000 retained draws in the
    # reversal run match the full notebook. No adaptation in production.
    first_n = pilot ? 250 : parse(Int, get(ENV, "PATHOGEN_LINKED_SWEEPS", "9000"))
    second_n = pilot ? 250 : 8000
    a = compare(folder, fit, seeds, "linked", linked, warm, first_n)
    GC.gc()
    b = compare(folder, fit, seeds, "reversals", reversal, warm, second_n)
    budget = min(a.production, b.production)
    timings = DataFrame()
    for r in (a, b)
        # Match production costs using each measured average sweep time.
        # Report full-chain results as well to expose any truncation effect.
        matched = min(r.n, round(Int, r.n * budget / r.production))
        assess(folder, r.label, r.x, r.production; pilot)
        x = [name => values[1:matched, :] for (name, values) in r.x]
        assess(folder, r.label * "-matched", x, r.production * matched / r.n; pilot)
        push!(timings, (; r.label, dry, initialization, attempts, warm, r.warmup, r.n,
                        r.production, matched, budget); cols=:union)
    end
    CSV.write(joinpath(folder, "sir-times.csv"), timings)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
end
