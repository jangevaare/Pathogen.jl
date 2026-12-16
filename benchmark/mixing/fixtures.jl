using Distances: euclidean
using Pathogen
using Random: MersenneTwister, rand

const SIR_DATA_SEED = 11235
const SIR_CHAIN_SEEDS = (11235, 11236, 11237, 11238)

_sir_sparks(θ, pop, i) = θ[1]
_sir_no_sparks(θ, pop, i) = 0.0
_sir_one(θ, pop, i) = 1.0
_sir_distance(θ, pop, i, k) = pop.distances[k, i]^(-θ[1])
_sir_removal(θ, pop, i) = θ[1] * pop.risks[i, :riskfactor1]

"""
    sir_fixture(model; data_seed=SIR_DATA_SEED)

Generate one fixed dataset and an empty MCMC object. The `:tn` and `:phylo`
fixtures use the corresponding SIR notebooks' data generation and priors.
The `:phylo_ascertained` control uses independent uniform observation delays,
matching inference bounds, and a fixed zero sparks rate. It repeats the study
until all infections are observed and all infected individuals have recovered.
The same population is used across attempts.
"""
function sir_fixture(model::Symbol; data_seed::Integer=SIR_DATA_SEED)
    model in (:tn, :phylo, :phylo_ascertained) ||
        throw(ArgumentError("Unknown SIR fixture $model"))
    rng = MersenneTwister(data_seed)
    n = 100
    risks = DataFrame(x=rand(rng, Uniform(0, 15), n),
                      y=rand(rng, Uniform(0, 30), n),
                      riskfactor1=rand(rng, Gamma(), n))
    points = eachrow(Matrix(select(risks, :x, :y)))
    population = Population(risks, [euclidean(a, b) for a in points, b in points])
    starting_states = [State_I; fill(State_S, n - 1)]
    phylo = model != :tn
    ascertained = model == :phylo_ascertained
    sparks = phylo ? _sir_no_sparks : _sir_sparks
    functions = RiskFunctions{SIR}(sparks, _sir_one, _sir_distance, _sir_one, _sir_removal)
    parameters = RiskParameters{SIR}(phylo ? Float64[] : [0.0001], Float64[],
                                    [4.0], Float64[], [0.1])
    spark_prior = ascertained ? UnivariateDistribution[] : [Exponential(0.0001)]
    priors = RiskPriors{SIR}(spark_prior, UnivariateDistribution[],
                            [Uniform(1.0, 7.0)], UnivariateDistribution[],
                            [Uniform(0.0, 1.0)])

    if model == :tn
        simulation = Simulation(population, starting_states, functions, parameters)
        simulate!(rng, simulation; tmax=200.0)
        observations = observe(rng, simulation, Uniform(0.0, 2.5), Uniform(0.5, 2.5); force=true)
        mcmc = MCMC(observations, EventExtents{SIR}(5.0, 5.0), population,
                    starting_states, functions, priors)
        return (; model, simulation, mcmc, data_rng=rng, data_seed, data_attempts=1)
    end

    infection_delay = ascertained ? Uniform(0.0, 0.005) : Uniform(0.5, 2.5)
    removal_delay = ascertained ? Uniform(0.0, 2.5) : Uniform(0.5, 2.5)
    extents = ascertained ? EventExtents{SIR}(0.005, 2.5) : EventExtents{SIR}(5.0, 5.0)
    sm_prior = UnivariateDistribution[Uniform(0.0, 1.0)]
    for data_attempts in 1:(ascertained ? 100 : 1)
        simulation = Simulation(population, starting_states, functions, parameters, JC69(0.5))
        simulate!(rng, simulation; tmax=ascertained ? 10_000.0 : 200.0)
        observations = observe(rng, simulation, infection_delay, removal_delay; seq_len=100)
        if ascertained
            infected = .!isnan.(simulation.events.infection)
            # Check each case against the original independent reporting draws.
            # Forcing detection within each realized duration changes their density.
            count(isfinite, simulation.events.infection) > 0 || continue
            all(isfinite, simulation.events.removal[infected]) || continue
            all(.!isnan.(observations.infection[infected])) || continue
        end
        mcmc = MCMC(observations, extents, population, starting_states,
                    functions, priors, JC69abs, sm_prior)
        return (; model, simulation, mcmc, data_rng=rng, data_seed, data_attempts)
    end
    error("No fully ascertained PhyloILM dataset in 100 attempts with seed $data_seed")
end

"""
    sir_start(fixture, seed=fixture.data_seed; attempts=5_000)

Create one independently initialized chain. The data seed continues the
notebook's RNG stream. Every other seed starts a fresh stream after data
generation. Copy the result to pair both the initial state and the sampling
stream across sampler variants within one Pathogen revision.
"""
function sir_start(fixture, seed::Integer=fixture.data_seed; attempts::Integer=5_000)
    rng = seed == fixture.data_seed ? copy(fixture.data_rng) : MersenneTwister(seed)
    mcmc = deepcopy(fixture.mcmc)
    if isdefined(Pathogen, :EpidemicSampler)
        start!(rng, mcmc; attempts=Int(attempts), progress=false)
    else
        start!(rng, mcmc; attempts=Int(attempts))
    end
    length(mcmc.markov_chains) == 1 ||
        error("Could not initialize $(fixture.model) with seed $seed and $attempts attempts")
    return (; mcmc, rng, seed)
end
