# Check conventional, TN and genetic fits against independent integrals.
# Run in the examples environment. See validation.md for commands.
module CompactValidation

using Pathogen, Random
include("../examples/PhyloILM SIR Simulation/slice_risk.jl")
include("diagnostics.jl")

const lower, upper = 0.05, 0.95
const slow, fast = 0.04, 0.40
const sites = 4

function fixture(model)
    pop = Population(DataFrame(id=1:3))
    initial = [:I, :S, :S]
    # A infects B at rate 1. Once B has acquired, the total rate for C
    # is 1, split into 1-θ from A and θ from B.
    unit(p, pop, i) = 1.0
    function pair(p, pop, i, j)
        i == 2 && j == 1 && return 1.0
        i == 3 && j == 1 && return 1 - p[1]
        i == 3 && j == 2 && return p[1]
        return 0.0
    end
    rf = RiskFunctions{SI}((p, pop, i) -> 0.0, unit, pair, unit)
    fixed = UnivariateDistribution[]
    priors = RiskPriors{SI}(fixed, fixed, [Uniform(lower, upper)], fixed)
    dates = [-Inf, 1.0, 3.0]
    bounds = EventExtents{SI}(1.0)
    if model == PhyloILM
        data = Union{Nothing,RNASeq}[nothing, RNASeq("AAAA"), RNASeq("AAAA")]
        return MCMC(EventObservations{SI}(dates, data), bounds, pop, initial, rf, priors,
                    JC69abs, UnivariateDistribution[Uniform(slow, fast)])
    end
    return MCMC(EventObservations{SI}(model, dates), bounds, pop, initial, rf, priors)
end

# Samples from B and C coincide at each synthetic site. JC69 with
# Q_ij = λ/4 for i != j has P_ii(t) = (1 + 3 exp(-λt))/4.
# A is unsampled. When B infects C, B's sample at time 1 lies on the
# ancestral branch and the two leaves are distance 2 apart. Otherwise
# they diverge when A infects B, at time u.
function genetic_density(u, λ, from_b)
    distance = from_b ? 2.0 : 4 - 2u
    return ((1 + 3exp(-λ * distance)) / 16)^sites
end

function reference(genetic, n)
    # At fixed θ the two sources have weights (1-θ)/(2-θ) and θ/(2-θ).
    # Integrate them and their first moments analytically.
    width = upper - lower
    logratio = log((2-lower)/(2-upper))
    a, b = width - logratio, 2logratio - width
    θint = (upper^2 - lower^2) / 2
    aθ, bθ = θint - b, 2b - θint
    # Composite Simpson weights. The constant factors cancel in ratios.
    iseven(n) || error("Use an even number of intervals")
    weight(i) = i == 0 || i == n ? 1 : isodd(i) ? 4 : 2
    z = θsum = λsum = usum = bsum = 0.0
    for i in 0:n, j in (genetic ? (0:n) : (0:0))
        u, λ = i/n, slow + (fast-slow)*j/n
        f = genetic ? genetic_density(u, λ, false) : 1.0
        g = genetic ? genetic_density(u, λ, true) : 1.0
        w = weight(i) * weight(j) * exp(u)
        mass = w * (a*f + b*g)
        z += mass
        θsum += w * (aθ*f + bθ*g)
        λsum += λ * mass
        usum += u * mass
        bsum += w * b*g
    end
    # C's acquisition time has independent density proportional to exp(-v)
    # between 2 and 3, regardless of who transmitted.
    result = Dict("Risk share" => θsum/z, "Time of B" => usum/z,
                  "Time of C" => 3 - 1/expm1(1.0), "B infected C" => bsum/z)
    genetic && (result["Substitution rate"] = λsum/z)
    return result
end

function verify(fit, c, k, model)
    _, u, v = c.events[k].infection
    θ = c.risk_parameters[k].infectivity[1]
    marginal = model == ContinuousTimeILM
    from_b = !marginal && c.transmission_network[k].internal[2, 3]
    score = replay(fit, c, k)
    @assert 0 <= u <= 1 && 2 <= v <= 3
    @assert score.epidemic ≈ -log(2-θ) - (v-u)
    @assert score.observation == 0
    @assert score.source ≈ (marginal ? 0.0 : log(from_b ? θ : 1-θ))
    prior = -log(upper - lower)
    if model == PhyloILM
        λ = c.substitution_model[k].λ
        prior -= log(fast - slow)
        @assert isapprox(score.genetic, log(genetic_density(u, λ, from_b)); atol=1e-10)
    else
        @assert score.genetic == 0
    end
    @assert score.prior ≈ prior
    @assert sum(score) ≈ c.log_posterior[k]
end

function start_four(model, seeds)
    fit = fixture(model)
    streams = MersenneTwister.(seeds)
    for rng in streams
        start!(rng, fit; attempts=1)
    end
    @assert length(fit.markov_chains) == 4
    return fit, streams
end

function sweeps!(fit, streams, n, model, settings)
    risk = fill(0.24^2, 1, 1)
    clock = fill(0.085^2, 1, 1)
    covariance = model == PhyloILM ? (risk, clock) : (risk,)
    for (rng,c) in zip(streams, fit.markov_chains)
        iterate!(rng, c, fit, n, covariance..., 0.36; event_batches=2, settings...,
                 adapt_cov=0, progress=false)
    end
end

function extract(fit, model, warm, n)
    grid(f) = [Float64(f(c, k)) for k in warm+2:warm+n+1, c in fit.markov_chains]
    θ = grid((c,k) -> c.risk_parameters[k].infectivity[1])
    series = ["Risk share" => θ, "Time of B" => grid((c,k) -> c.events[k].infection[2]),
              "Time of C" => grid((c,k) -> c.events[k].infection[3])]
    if model == PhyloILM
        push!(series, "Substitution rate" => grid((c,k) -> c.substitution_model[k].λ))
    end
    if model == ContinuousTimeILM
        probs = source_probabilities(fit; burnin=warm+1)
        @assert probs.internal[2, 3] ≈ mean(θ)
        # The probability of B infecting C is exactly θ on each draw.
        push!(series, "B infected C" => θ)
    else
        push!(series, "B infected C" => grid((c,k) -> c.transmission_network[k].internal[2,3]))
    end
    return series
end

function run_model(label, model, seeds, settings, warm, n)
    dry = @elapsed begin
        tiny, short_streams = start_four(model, seeds)
        sweeps!(tiny, short_streams, 20, model, settings)
        for c in tiny.markov_chains, k in eachindex(c.events)
            verify(tiny, c, k, model)
        end
        extract(tiny, model, 0, 20)
    end
    initialization = @elapsed fit, streams = start_four(model, seeds)
    for c in fit.markov_chains
        println(label, " initial ", first(c.events).infection[2:3], " risk ",
                first(c.risk_parameters).infectivity[1],
                model == PhyloILM ? " clock $(first(c.substitution_model).λ)" : "",
                model == ContinuousTimeILM ? "" : " from B $(first(c.transmission_network).internal[2,3])")
    end
    warmup = @elapsed sweeps!(fit, streams, warm, model, settings)
    GC.gc()
    production = @elapsed sweeps!(fit, streams, n, model, settings)
    for c in fit.markov_chains, k in unique([1; collect(warm+1:100:warm+n+1); warm+n+1])
        verify(fit, c, k, model)
    end
    GC.gc()
    extraction = @elapsed series = extract(fit, model, warm, n)
    bytes = Base.summarysize(fit)
    println(label, " times ", (dry, initialization, warmup, production, extraction),
            "  bytes ", bytes)
    flush(stdout)
    return (; label, model, series, dry, initialization, warmup, production, extraction, bytes)
end

function main()
    folder = run_directory("one-pass source")
    pilot = get(ENV,"PATHOGEN_PILOT","false") == "true"
    warm, n = pilot ? (80, 350) : (1_000, 40_000)
    seeds = 9301:9304
    settings = [
        ("integrated", ContinuousTimeILM, NamedTuple()),
        ("network", TNILM, (condition_on_network=true,)),
        ("phylo-joint", PhyloILM, (split_parameters=false,)),
        ("phylo-split", PhyloILM, (split_parameters=true,)),
        ("phylo-slice", PhyloILM, (split_parameters=true, DA_couple=true,
                                  risk_update=slice_risk_update(0.4)))]
    times = DataFrame()
    for genetic in (false, true)
        exact = reference(genetic, 512)
        coarse = reference(genetic, 256)
        @assert maximum(abs(exact[k] - coarse[k]) for k in keys(exact)) < 1e-9
        println("Reference ", exact)
        runs = [run_model(label, model, seeds, args, warm, n) for (label,model,args) in settings
                if (model == PhyloILM) == genetic]
        budget = minimum(r.production + r.extraction for r in runs)
        for r in runs
            seconds = r.production + r.extraction
            matched = min(n, round(Int, n*budget/seconds))
            push!(times, (; r.label, r.dry, r.initialization, warm, r.warmup, n,
                          r.production, r.extraction, r.bytes, matched, budget); cols=:union)
            assess(folder, r.label, r.series, seconds; reference=exact, pilot)
            subset = [name => data[1:matched,:] for (name,data) in r.series]
            assess(folder, r.label * "-matched", subset, seconds*matched/n; reference=exact, pilot)
        end
    end
    CSV.write(joinpath(folder, "compact-times.csv"), times)
end

abspath(PROGRAM_FILE) == (@__FILE__) && main()

end # module
