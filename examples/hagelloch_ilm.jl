# julia --project=examples examples/hagelloch_ilm.jl
# A short API and likelihood check. See the Hagelloch notebook for full runs.
using CSV, DataFrames, Distances, Pathogen, Random
using LinearAlgebra: Diagonal

function hagelloch_ilm(rng=MersenneTwister(4321); attempts=500, sweeps=100)
    data = joinpath(@__DIR__, "1861 Hagelloch Measles", "data")
    risks = CSV.read(joinpath(data, "measles_hagelloch_1861_risk_factors.csv"), DataFrame)
    records = CSV.read(joinpath(data, "measles_hagelloch_1861_observations.csv"), DataFrame)
    removed = [isnan(d) ? r + 4 : min(r + 4, d) for (r, d) in zip(records.rash, records.death)]
    onset = Float64.(records.prodrome)

    # Keep the notebook's definitions of household and classroom.
    points = eachrow(Matrix(select(risks, :x, :y)))
    distance = [euclidean(a, b) for a in points, b in points]
    classroom = [a == b && a != 0 for a in risks.class, b in risks.class]
    household = distance .== 0.0
    distance[household] .= Inf
    pop = Population(risks, tuple.(distance, classroom, household))

    constant_risk(p, pop, i) = p[1]
    unit_risk(p, pop, i) = 1.0
    function pair_risk(p, pop, i, j)
        d, classroom, household = pop.distances[j, i]
        return p[1] * d^(-p[2]) + p[3] * classroom + p[4] * household
    end
    rf = RiskFunctions{SEIR}(constant_risk, unit_risk, pair_risk, unit_risk,
                             constant_risk, constant_risk)
    fixed = UnivariateDistribution[]
    pair_priors = [Uniform(0.0, 7.0), Uniform(0.0, 7.0), Uniform(0.0, 1.0), Uniform(0.0, 1.0)]
    priors = RiskPriors{SEIR}([Uniform(0.0, 0.1)], fixed, pair_priors, fixed,
                              [Uniform(0.0, 1.0)], [Uniform(0.0, 1.0)])
    extents = EventExtents{SEIR}((5.0, 14.0), 3.0, 2.0)

    # The notebook uses EventObservations{SEIR}(onset, removed) for a TN fit.
    # Use the same case roster and delay bounds with sources integrated out.
    obs = EventObservations{SEIR}(ContinuousTimeILM, onset, removed)
    fit = MCMC(obs, extents, pop, rf, priors)
    start!(rng, fit; attempts=attempts)
    widths = [0.0005, 0.8, 0.12, 0.003, 0.03, 0.006, 0.006]
    covariance = Matrix(Diagonal(widths .^ 2))
    iterate!(rng, fit, sweeps, covariance, 1.0; event_batches=10, adapt_cov=0, progress=false)
    chain = first(fit.markov_chains)
    @assert chain.transmission_network === nothing
    @assert sum(replay(fit, chain)) ≈ last(chain.log_posterior)
    skip = 1 + sweeps ÷ 2
    display(summary(fit; burnin=skip))

    # Compute assignment probabilities only when requested. The average
    # supports marginal questions. A cluster needs a complete sampled draw.
    probabilities = source_probabilities(fit; burnin=skip)
    network = sample_sources(rng, fit, chain)
    @assert sum(probabilities) ≈ length(onset)
    @assert sum(network) == length(onset)
    println("Mean number of external acquisitions in this short run = ", sum(probabilities.external))
    return (fit=fit, probabilities=probabilities, network=network)
end

if abspath(PROGRAM_FILE) == @__FILE__
    hagelloch_ilm()
end
