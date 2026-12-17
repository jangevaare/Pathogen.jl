# GKSwstype=100 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 \
# julia --project=docs benchmark/validation.jl /tmp/pathogen-validation
module HistoryValidation

using Pathogen, LinearAlgebra, Random
include("diagnostics.jl")
include("../test/interaction_oracle.jl")

const T = log(4.0)
const u = 0.6762752085397787 # Person 2's single known event in "examples/SIS Simulation and Inference/sis_visits.jl"
const seed = 81926
const starts = ((), (0.7T,), (0.1T, 0.4T), (0.2T, 0.3T, 0.8T))

# Independent numerical integration for an initially susceptible person.
# Spark ~ Gamma(2, 1/4), sensitivity ~ Beta(8, 2), recovery = 0.5.
# The Beta moments give E[s] = 0.8 and E[s(1-s)] = 16/110.
function uncertain_oracle(n)
    z, infected, never, rate, sensitivity = zeros(5)
    for k in 0:n
        a = 15.0 * k / n
        p = -a * expm1(-(a + 0.5) * T) / (a + 0.5)
        negative = 0.9 * (1 - p) + 0.2 * p
        weight = 16a * exp(-4a) * (k in (0, n) ? 1 : isodd(k) ? 4 : 2)
        z += weight * negative
        infected += weight * 0.2p
        never += weight * 0.9 * exp(-a * T)
        rate += weight * a * negative
        sensitivity += weight * (0.9 * 0.8 * (1 - p) + p * 16/110)
    end
    return Dict("Acquired" => 1 - never/z, "Infectious" => infected/z,
                "External rate" => rate/z, "Sensitivity" => sensitivity/z)
end

function sis_fit(scenario, family=ContinuousTimeILM)
    pair = scenario in (:interaction, :lower_sensitivity)
    sensitivity = scenario == :lower_sensitivity ? 0.6 : 0.8
    n = pair ? 2 : 1
    pop = Population(DataFrame(id=1:n))
    graph = DiseaseGraph(:SIS)
    if pair
        rates = (acquire=SourceRates(0.5, [0.0 1.0; 1.0 0.0]), recover=0.5)
        visits = [(1, T/3), (1, 2T/3), (1, T), (2, T/3), (2, T)]
        law = VisitSchedule(visits; missed=[false, true, false, false, false],
                            sensitivity, specificity=0.9)
        data = [false, missing, false, false, true]
        exact = interaction_oracle(u, sensitivity)
        reference = Dict("Acquired" => exact.acquired, "Infectious" => exact.infectious,
                         "Events" => exact.events, "First time capped at T" => exact.censored)
    elseif scenario == :uncertain
        rates = (acquire=(p, pop, i, states, period) -> p.spark, recover=0.5)
        law = VisitSchedule([(1, T)]; sensitivity=(i, t, p) -> p.sensitivity, specificity=0.9)
        data = [false]
        reference = uncertain_oracle(60_000)
        coarse = uncertain_oracle(30_000)
        @assert all(k -> abs(coarse[k] - reference[k]) < 1e-10, keys(reference))
    else
        rates = (acquire=0.5, recover=0.5)
        missed = scenario == :missed
        law = VisitSchedule([(1, T)]; sensitivity, specificity=0.9, missed=[missed])
        data = missed ? [missing] : [false]
        reference = Dict("Acquired" => (missed ? 1/2 : 5/17), "Infectious" => (missed ? 3/8 : 2/17))
    end
    model = EpidemicModel(family, graph, pop, fill(:S, n), (0.0, T), rates)
    rng = MersenneTwister(seed)
    if scenario == :uncertain
        fit = MCMC(model, law, data; hidden=[1], parameters=(spark=0.5, sensitivity=0.8),
                   priors=(spark=Gamma(2, 0.25), sensitivity=Beta(8, 2)))
    else
        fit = MCMC(model, law, data; hidden=[1])
    end
    for (c, times) in enumerate(starts)
        events = pair ? [Occurrence(1, 2, :acquire, u)] : Occurrence[]
        for (k, t) in enumerate(times)
            push!(events, Occurrence(k+1, 1, isodd(k) ? :acquire : :recover, t))
        end
        p = scenario == :uncertain ?
            (spark=(0.06, 0.25, 0.9, 1.7)[c], sensitivity=(0.98, 0.9, 0.65, 0.4)[c]) : nothing
        start!(rng, fit; history=History(graph, model.initial, model.window, events), parameters=p)
    end
    return fit, reference
end

function order_fit(family)
    pop = Population(DataFrame(name=["A", "B", "C"]))
    rates = (infection=SourceRates(0.0, [0.0 99.0 0.0; 99.0 0.0 0.0; 1.0 1.0 0.0]),)
    model = EpidemicModel(family, DiseaseGraph(SI), pop, [:S, :S, :I], (0, 3), rates)
    fit = MCMC(model; hidden=[1, 2])
    rng = MersenneTwister(seed)
    for (i, j) in ((1, 2), (2, 1), (1, 2), (2, 1))
        h = History(model.graph, model.initial, model.window,
                    [Occurrence(1, i, :infection, 1), Occurrence(2, j, :infection, 2)])
        start!(rng, fit; history=h)
    end
    return fit, Dict("A first" => 0.5, "B infected A" => 0.495)
end

function analyze_sis(folder, scenario, fit, reference, warm, n, seconds, pilot)
    rows = history_draws(fit, 1; burnin=warm+1)
    matrix(values) = reshape(Float64.(values), n, :)
    acquired = matrix(rows.acquired)
    times = matrix(coalesce.(rows.first_time, T))
    series = ["Acquired" => acquired, "Infectious" => matrix(rows.infectious),
              "Events" => matrix(rows.events), "First time capped at T" => times]
    if scenario == :uncertain
        push!(series, "External rate" => matrix(rows.spark), "Sensitivity" => matrix(rows.sensitivity))
    end
    assess(folder, string(scenario), series, seconds; reference, pilot)
    estimates = [conditional_estimate("First time", times .* acquired, acquired)]
    if scenario in (:interaction, :lower_sensitivity)
        # Average rate fractions conditional on acquisition. Check the public
        # retrospective summary independently from the same retained paths.
        numerator = (2/3) .* (times .> u) .* acquired
        push!(estimates, conditional_estimate("From person 2", numerator, acquired))
        attribution = source_probabilities(fit, 1; burnin=warm+1)
        @assert attribution.occurrence == mean(acquired)
        @assert get(attribution.probabilities, (2, 1), 0.0) ≈ estimates[2].estimate
        exact = interaction_oracle(u, scenario == :interaction ? 0.8 : 0.6)
        for (entry, truth) in zip(estimates, (exact.first_time, exact.from_other))
            @assert pilot || abs(entry.estimate - truth) < 6 * entry.mcse
        end
    end
    CSV.write(joinpath(folder, string(scenario) * "-conditional.csv"), estimates)
end

function source_statistic(d, model)
    if d.sources !== nothing
        return any(x -> x.child.individual == 1 && x.source == Episode(2, 1), d.sources)
    end
    h = d.history
    a = first(acquisitions(h, 1))
    probabilities = source_probabilities(model, h)[Episode(1, a.id)]
    return get(probabilities, Episode(2, 1), 0.0)
end

function source_grid(fit, rows)
    return [source_statistic(c.draws[i], fit.problem.model) for i in rows, c in fit.markov_chains]
end

function validate(folder, scenario, warm, n, pilot)
    order = scenario in (:marginal, :joint)
    build() = order ? order_fit(scenario == :marginal ? ContinuousTimeILM : TNILM) : sis_fit(scenario)
    moves = order ? (ExchangePaths(),) : (WholePath(), ParameterMove())
    dry = @elapsed begin
        practice, _ = build()
        iterate!(practice, 20; moves)
    end
    initialization = @elapsed begin
        fit, reference = build()
    end
    warmup = @elapsed iterate!(fit, warm; moves)
    GC.gc()
    production = @elapsed iterate!(fit, n; moves)
    println(scenario, " inclusive pilot / initialization / warmup / production (s) ",
            (dry, initialization, warmup, production), "  bytes retained ", Base.summarysize(fit))
    for c in fit.markov_chains, d in c.draws[1:100:end]
        @assert sum(replay(fit, d)) ≈ sum(d.score)
    end
    if order
        grid(f) = [f(c.draws[i]) for i in warm+2:warm+n+1, c in fit.markov_chains]
        first_a = grid(d -> first(d.history).individual == 1)
        # Charge the source summary for computing the conditional probabilities
        # after a marginal run, or reading the corresponding saved joint links.
        source_grid(fit, 1:3)
        extraction = @elapsed from_b = source_grid(fit, warm+2:warm+n+1)
        assess(folder, string(scenario), ["A first" => first_a, "B infected A" => from_b],
               production; reference, pilot, extra=Dict("B infected A" => extraction))
    else
        analyze_sis(folder, scenario, fit, reference, warm, n, production, pilot)
    end
    return (; scenario, dry, initialization, warmup, production, warm, n)
end

function main()
    folder = run_directory("fixed-window validation")
    pilot = get(ENV, "PATHOGEN_PILOT", "false") == "true"
    warm, n = pilot ? (100, 500) : (1000, 20_000)
    println("Seed ", seed, ", warmup ", warm, ", retained per chain ", n, ", known time ", u)
    scenarios = (:negative, :missed, :interaction, :lower_sensitivity, :uncertain, :marginal, :joint)
    timings = [validate(folder, scenario, warm, n, pilot) for scenario in scenarios]
    CSV.write(joinpath(folder, "timings.csv"), timings)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
end
