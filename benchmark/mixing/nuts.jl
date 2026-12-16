isdefined(@__MODULE__, :SIRRiskDensity) || include("sir_density.jl")

import AdvancedHMC
using Random: AbstractRNG

"""Use a fixed-history SIR risk density as the score of a Pathogen parameter target."""
mutable struct SIRScore{D<:SIRRiskDensity}
    density::D
    calls::Int
end
SIRScore(density::SIRRiskDensity) = SIRScore(density, 0)

function (score::SIRScore)(x)
    score.calls += 1
    return LogDensityProblems.logdensity(score.density, x)
end

"""
    ConditionalNUTS(; step_size=0.25, target_acceptance=0.8, max_depth=8, diagonal=false)

Use one AdvancedHMC multinomial NUTS transition on a `ParameterTarget` with
a `SIRScore`. The sampler uses dual averaging through the cumulative
`adapt_until` sweep and a unit metric in Pathogen's unconstrained coordinates.
With `diagonal=true`, use AdvancedHMC's windowed diagonal mass adaptation
during a finite warmup. Short warmups can finish before the first window.
It returns natural-scale parameters and keeps only tuning state between
sweeps. Load this benchmark adapter in an environment with AdvancedHMC.
"""
struct ConditionalNUTS <: Pathogen.AbstractParameterUpdate
    step_size::Float64
    target_acceptance::Float64
    max_depth::Int
    diagonal::Bool
    function ConditionalNUTS(; step_size::Real=0.25, target_acceptance::Real=0.8,
                             max_depth::Integer=8, diagonal::Bool=false)
        step = Float64(step_size)
        acceptance = Float64(target_acceptance)
        isfinite(step) && step > 0 || throw(ArgumentError("Step size must be positive and finite"))
        0 < acceptance < 1 || throw(ArgumentError("Target acceptance must be between zero and one"))
        max_depth >= 1 || throw(ArgumentError("Maximum tree depth must be positive"))
        return new(step, acceptance, max_depth, diagonal)
    end
end

struct _ConditionalNUTSState{A,M}
    step_size::Float64
    adaptor::A
    inverse_mass::M
end

function _nuts_adaptor(update, inverse_mass, iteration, adapt_until)
    iteration > adapt_until && return nothing
    step = AdvancedHMC.StepSizeAdaptor(update.target_acceptance, update.step_size)
    update.diagonal || return step
    adapt_until == typemax(Int) &&
        throw(ArgumentError("Specify a finite adapt_until for diagonal mass adaptation"))
    metric = AdvancedHMC.DiagEuclideanMetric(inverse_mass)
    adaptor = AdvancedHMC.StanHMCAdaptor(AdvancedHMC.MassMatrixAdaptor(metric), step)
    AdvancedHMC.Adaptation.initialize!(adaptor, adapt_until - iteration + 1)
    return adaptor
end

mutable struct _NUTSLogDensity{T}
    target::T
    gradient_calls::Int
    support_failure::Bool
end

function _NUTSLogDensity(target::Pathogen.ParameterTarget{<:SIRScore})
    density = target.logdensity.density
    priors = density.sparks_prior === nothing ?
        (density.decay_prior, density.removal_prior) :
        (density.sparks_prior, density.decay_prior, density.removal_prior)
    length(target) == length(priors) || throw(DimensionMismatch("Wrong number of SIR priors"))
    all(i -> target.priors[i] == priors[i], eachindex(priors)) ||
        throw(ArgumentError("The NUTS transforms need the priors used by the SIR density"))
    return _NUTSLogDensity(target, 0, false)
end

LogDensityProblems.capabilities(::Type{<:_NUTSLogDensity}) = LogDensityProblems.LogDensityOrder{1}()
LogDensityProblems.dimension(problem::_NUTSLogDensity) = length(problem.target)
LogDensityProblems.logdensity(problem::_NUTSLogDensity, z) =
    Pathogen._UnconstrainedTarget(problem.target)(z)

# Differentiate log π(x(z)) + log |dx/dz| in each coordinate. The
# exponential prior uses x = exp(z), while the uniforms use scaled logits.
_nuts_gradient(derivative, x, ::Exponential) = derivative * x + 1
function _nuts_gradient(derivative, x, prior::Uniform)
    lower, upper = minimum(prior), maximum(prior)
    p = (x - lower) / (upper - lower)
    return derivative * (p * (upper - x)) + (1 - 2p)
end

function LogDensityProblems.logdensity_and_gradient(problem::_NUTSLogDensity, z::AbstractVector)
    problem.gradient_calls += 1
    target = problem.target
    x, logjac = Pathogen._unlink_parameters(target.priors, z)
    if !isfinite(logjac)
        problem.support_failure = true
        return oftype(zero(eltype(z)), -Inf), zeros(eltype(z), length(z))
    end
    value, gradient = LogDensityProblems.logdensity_and_gradient(target.logdensity.density, x)
    if !isfinite(value)
        problem.support_failure = true
        return value, gradient
    end
    for i in eachindex(gradient)
        gradient[i] = _nuts_gradient(gradient[i], x[i], target.priors[i])
    end
    score = value + logjac
    if !isfinite(score) || !all(isfinite, gradient)
        # A failed numerical evaluation must terminate the tree expansion.
        return oftype(score, -Inf), fill!(gradient, 0)
    end
    return score, gradient
end

function Pathogen.parameter_step(rng::AbstractRNG, update::ConditionalNUTS,
                                 target::Pathogen.ParameterTarget{<:SIRScore}, current, state;
                                 covariance, iteration, adapt_until)
    if state === nothing
        step_size = update.step_size
        inverse_mass = update.diagonal ? ones(length(current)) : nothing
        adaptor = _nuts_adaptor(update, inverse_mass, iteration, adapt_until)
    else
        (; step_size, adaptor, inverse_mass) = state
    end
    if adaptor !== nothing && iteration > adapt_until
        # The caller may shorten warmup between chunks.
        AdvancedHMC.Adaptation.finalize!(adaptor)
        step_size = AdvancedHMC.Adaptation.getϵ(adaptor)
        adaptor = nothing
    end

    problem = _NUTSLogDensity(target)
    z = Pathogen._link_parameters(target.priors, Float64.(current))
    metric = update.diagonal ? AdvancedHMC.DiagEuclideanMetric(inverse_mass) :
                               AdvancedHMC.UnitEuclideanMetric(length(z))
    hamiltonian = AdvancedHMC.Hamiltonian(metric, problem)
    # Rebuild the score and gradient at the current position because the last
    # sweep may have changed the event history or the retained parents.
    initial = AdvancedHMC.phasepoint(rng, z, hamiltonian)
    isfinite(initial) || throw(ArgumentError("NUTS needs a finite current conditional score and gradient"))
    trajectory = AdvancedHMC.Trajectory{AdvancedHMC.MultinomialTS}(
        AdvancedHMC.Leapfrog(step_size),
        AdvancedHMC.GeneralisedNoUTurn(max_depth=update.max_depth))
    transition = AdvancedHMC.transition(rng, hamiltonian, trajectory, initial)
    stats = transition.stat
    selected = transition.z.θ
    parameters = current
    if selected != z
        parameters, logjac = Pathogen._unlink_parameters(target.priors, selected)
        isfinite(logjac) || error("NUTS selected a position outside the parameter support")
    end

    is_adapt = adaptor !== nothing
    next_step_size = step_size
    next_mass = inverse_mass
    if is_adapt
        AdvancedHMC.Adaptation.adapt!(adaptor, selected, stats.acceptance_rate)
        if update.diagonal
            # The adaptor mutates its estimate at window boundaries. Keep
            # the metric for the next sweep independent of that buffer.
            next_mass = copy(AdvancedHMC.Adaptation.getM⁻¹(adaptor))
        end
        if iteration < adapt_until
            next_step_size = AdvancedHMC.Adaptation.getϵ(adaptor)
        else
            AdvancedHMC.Adaptation.finalize!(adaptor)
            next_step_size = AdvancedHMC.Adaptation.getϵ(adaptor)
            adaptor = nothing
        end
    end
    state = _ConditionalNUTSState(next_step_size, adaptor, next_mass)
    info = (; gradient_calls=problem.gradient_calls, divergence=stats.numerical_error,
            stats.tree_depth, stats.n_steps, stats.step_size, stats.acceptance_rate,
            problem.support_failure, is_adapt)
    if update.diagonal
        info = merge(info, (min_inverse_mass=minimum(inverse_mass),
                            max_inverse_mass=maximum(inverse_mass)))
    end
    return (; parameters, state, accepted=nothing, info)
end
