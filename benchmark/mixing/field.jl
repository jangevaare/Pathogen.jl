using CSV: CSV
using DelimitedFiles: readdlm
using Distances: euclidean
using LinearAlgebra: Diagonal
using Pathogen
using Random: AbstractRNG, MersenneTwister, rand
using Statistics: median

const FIELD_EXAMPLES_DIR = joinpath(@__DIR__, "..", "..", "examples")

_field_constant(θ, pop, i) = θ[1]
_field_zero(θ, pop, i) = 0.0
_field_one(θ, pop, i) = 1.0
_tomato_pair(θ, pop, i, k) = θ[1] * pop.distances[k, i]^(-θ[2])

function _hagelloch_pair(θ, pop, i, k)
    distance, classroom, household = pop.distances[k, i]
    return θ[1] * distance^(-θ[2]) + θ[3] * classroom + θ[4] * household
end

function _field_distances(risks)
    points = eachrow(Matrix(select(risks, :x, :y)))
    return [euclidean(a, b) for a in points, b in points]
end

function _hagelloch_fixture()
    data_dir = joinpath(FIELD_EXAMPLES_DIR, "1861 Hagelloch Measles", "data")
    risks = CSV.read(joinpath(data_dir, "measles_hagelloch_1861_risk_factors.csv"), DataFrame)
    distances = _field_distances(risks)
    # Use the median over unordered, distinct-location child pairs. This fixes
    # the reference using the observed coordinates before sampling.
    d0 = median([distances[k, i] for i in axes(distances, 2) for k in 1:(i - 1)
                 if 0.0 < distances[k, i] < Inf])
    same_class = [a == b && a != 0 for a in risks.class, b in risks.class]
    same_household = distances .== 0.0
    distances[same_household] .= Inf
    population = Population(risks, tuple.(distances, same_class, same_household))

    records = CSV.read(joinpath(data_dir, "measles_hagelloch_1861_observations.csv"), DataFrame)
    removed = [isnan(death) ? rash + 4 : min(rash + 4, death)
               for (rash, death) in zip(records.rash, records.death)]
    observations = EventObservations{SEIR}(Float64.(records.prodrome), removed)
    extents = EventExtents{SEIR}((5.0, 14.0), 3.0, 2.0)
    functions = RiskFunctions{SEIR}(_field_constant, _field_one, _hagelloch_pair,
                                  _field_one, _field_constant, _field_constant)
    pair_priors = [Uniform(0.0, 7.0), Uniform(0.0, 7.0), Uniform(0.0, 1.0), Uniform(0.0, 1.0)]
    priors = RiskPriors{SEIR}([Uniform(0.0, 0.1)], UnivariateDistribution[],
                            pair_priors, UnivariateDistribution[],
                            [Uniform(0.0, 1.0)], [Uniform(0.0, 1.0)])
    mcmc = MCMC(observations, extents, population, functions, priors)
    return (model=:hagelloch, mcmc=mcmc, seeds=(4321, 4322, 4323, 4324), d0=d0,
            pilot_attempts=2_500, pilot_sd=(0.0005, 0.8, 0.12, 0.003, 0.03, 0.006, 0.006),
            event_times=BatchedEventMoves(1.0; batches=10), condition_on_network=true)
end

function _tomato_fixture()
    data_dir = joinpath(FIELD_EXAMPLES_DIR, "Tomato Spotted Wilt Virus")
    risks = CSV.read(joinpath(data_dir, "plant_locations.csv"), DataFrame;
                     types=[Int64, Float64, Float64])
    population = Population(risks, _field_distances(risks))
    observed = vec(readdlm(joinpath(data_dir, "infection_observations.csv"), Float64))
    observations = EventObservations{SI}(observed)
    initial = observations.infection .<= 42.0
    states = [infected ? State_I : State_S for infected in initial]
    observations.infection[initial] .= -Inf
    extents = EventExtents{SI}(14.0)
    functions = RiskFunctions{SI}(_field_zero, _field_one, _tomato_pair, _field_one)
    priors = RiskPriors{SI}(UnivariateDistribution[], UnivariateDistribution[],
                          [Gamma(1.0, 0.5), Gamma(1.0, 1.0)], UnivariateDistribution[])
    mcmc = MCMC(observations, extents, population, states, functions, priors)
    return (model=:tomato, mcmc=mcmc, seeds=(5432, 5433, 5434, 5435), d0=nothing,
            pilot_attempts=1_500, pilot_sd=(0.0002, 0.10),
            event_times=BatchedEventMoves(2.0; batches=20), condition_on_network=false)
end

"""
    field_fixture(:hagelloch | :tomato)

Load the original example's data, likelihood inputs, priors and event
strategy. The fixture has an empty MCMC object and the four pilot seeds.
"""
function field_fixture(model::Symbol)
    model == :hagelloch && return _hagelloch_fixture()
    model == :tomato && return _tomato_fixture()
    throw(ArgumentError("Unknown field fixture $model"))
end

"""
    field_start(fixture, seed=first(fixture.seeds); attempts=fixture.pilot_attempts)

Initialize one field-data chain with a fresh RNG. Keep this result to pair
both the initial state and the advancing RNG across sampler configurations.
"""
function field_start(fixture, seed::Integer=first(fixture.seeds);
                     attempts::Integer=fixture.pilot_attempts)
    isempty(fixture.mcmc.markov_chains) || throw(ArgumentError("Expected an empty field fixture"))
    rng = MersenneTwister(seed)
    mcmc = deepcopy(fixture.mcmc)
    start!(rng, mcmc; attempts=Int(attempts), progress=false)
    length(mcmc.markov_chains) == 1 ||
        error("Could not initialize $(fixture.model) with seed $seed and $attempts attempts")
    return (; model=fixture.model, mcmc, rng, seed, attempts)
end

# The update type fixes the reference distance for a chain's covariance.
# A unit reference gives the plain log κ1 control.
struct HagellochLogMH{LogDistance} <: AbstractParameterUpdate
    covariance::Union{Nothing, Matrix{Float64}}
end

function HagellochLogMH(d0::Real, covariance=nothing)
    distance = Float64(d0)
    isfinite(distance) && distance > 0 ||
        throw(ArgumentError("The reference distance must be finite and positive"))
    return HagellochLogMH{log(distance)}(covariance)
end

function _hagelloch_link(::HagellochLogMH{L}, priors, x) where L
    z = Pathogen._link_parameters(priors, x)
    z[2] = log(x[2]) - x[3] * L
    return z
end

function _hagelloch_unlink(::HagellochLogMH{L}, priors, z) where L
    x = similar(z)
    logjac = zero(eltype(z))
    for i in eachindex(z)
        i == 2 && continue
        x[i], correction = Pathogen._unlink(z[i], priors[i])
        logjac += correction
    end
    log_scale = z[2] + x[3] * L
    x[2] = exp(log_scale)
    # ∂κ1/∂α = κ1. The extra derivative with respect to the linked β
    # is off the diagonal of a triangular inverse Jacobian.
    return x, logjac + log_scale
end

function Pathogen._initial_covariance(update::HagellochLogMH, priors)
    length(priors) == 7 || throw(ArgumentError("Expected seven Hagelloch risk priors"))
    return Pathogen._initial_covariance(TransformedMH(update.covariance), priors)
end

Pathogen._adaptation_values(update::HagellochLogMH, priors, x) = _hagelloch_link(update, priors, x)

function Pathogen.parameter_step(rng::AbstractRNG, update::HagellochLogMH,
                                 target::ParameterTarget, current, state;
                                 covariance, iteration, adapt_until)
    priors = target.priors
    z = _hagelloch_link(update, priors, current)
    znew = rand(rng, MvNormal(z, covariance))
    candidate, newjac = _hagelloch_unlink(update, priors, znew)
    _, oldjac = _hagelloch_unlink(update, priors, z)
    supported = isfinite(newjac) &&
        all(i -> minimum(priors[i]) < candidate[i] < maximum(priors[i]), eachindex(candidate))
    old = target(current)
    new = supported ? target(candidate) : -Inf
    accepted = log(rand(rng)) <= new - old + (newjac - oldjac) && isfinite(new)
    return (parameters=accepted ? candidate : current, state=nothing, accepted=accepted,
            info=(support_failure=!isfinite(new),))
end

function _field_covariance(sd, d)
    sd === nothing && return nothing
    scales = sd isa Real ? fill(Float64(sd), d) : Float64[σ for σ in sd]
    length(scales) == d || throw(DimensionMismatch("Expected $d proposal standard deviations"))
    variances = abs2.(scales)
    all(s -> isfinite(s) && s > 0, scales) && all(v -> isfinite(v) && v > 0, variances) ||
        throw(ArgumentError("Proposal standard deviations and variances must be finite and positive"))
    return Matrix(Diagonal(variances))
end

"""
    field_sampler(fixture, variant=:raw; proposal_sd=nothing,
                  event_times=fixture.event_times, condition_on_network=fixture.condition_on_network)

Build one TN-ILM block configuration. Variants include `:raw` (default
natural-scale proposal), `:pilot` (natural-scale pilot widths), `:transformed`
(standard prior links), `:plain_log` (Hagelloch with log κ1), and
`:reference_distance` (Hagelloch with α at the fixed reference distance).
`proposal_sd` overrides the starting widths in the update's own coordinates.
"""
function field_sampler(fixture, variant::Symbol=:raw; proposal_sd=nothing,
                       event_times=fixture.event_times,
                       condition_on_network::Bool=fixture.condition_on_network)
    sd = variant == :pilot && proposal_sd === nothing ? fixture.pilot_sd : proposal_sd
    covariance = _field_covariance(sd, length(fixture.mcmc.risk_priors))
    risk = if variant in (:raw, :pilot)
        AdaptiveMH(covariance)
    elseif variant == :transformed
        TransformedMH(covariance)
    elseif fixture.model == :hagelloch && variant in (:plain_log, :reference_distance)
        HagellochLogMH(variant == :plain_log ? 1.0 : fixture.d0, covariance)
    else
        throw(ArgumentError("Unknown sampler $variant for $(fixture.model)"))
    end
    return EpidemicSampler(; risk_parameters=risk, event_times,
                           transmission_network=ConditionalNetworkDraw(; condition_on_network))
end

"""
    field_run(initialized, sampler, sweeps; warmup=0, adapt_cov=100)

Append warmup and production sweeps to a fresh copy of the initialized
chain and RNG. Set `adapt_cov=0` for a fixed proposal. With positive
`adapt_cov`, covariance learning stops at the end of warmup.
"""
function field_run(initialized, sampler::EpidemicSampler, sweeps::Int;
                   warmup::Int=0, adapt_cov::Int=100)
    sweeps >= 0 || throw(ArgumentError("Production sweeps must be nonnegative"))
    warmup >= 0 || throw(ArgumentError("Warmup sweeps must be nonnegative"))
    length(only(initialized.mcmc.markov_chains)) == 0 ||
        throw(ArgumentError("Expected a newly initialized field chain"))
    mcmc, rng = deepcopy(initialized.mcmc), copy(initialized.rng)
    iterate!(rng, mcmc, warmup + sweeps, sampler; adapt_cov, adapt_until=warmup, progress=false)
    return (; initialized..., mcmc, rng, sampler, warmup, sweeps, adapt_cov)
end
