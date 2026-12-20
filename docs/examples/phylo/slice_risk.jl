# Run slice_example() after loading this file. See docs/src/examples.md for setup.
using Pathogen, Random
import AbstractMCMC, LogDensityProblems
using SliceSampling: RandPermGibbs, SliceSteppingOut

struct SliceRiskTarget{F}
    f::F
    nparams::Int
end

LogDensityProblems.capabilities(::Type{<:SliceRiskTarget}) =
    LogDensityProblems.LogDensityOrder{0}()
LogDensityProblems.dimension(target::SliceRiskTarget) = target.nparams
LogDensityProblems.logdensity(target::SliceRiskTarget, x) = target.f(x)

function slice_risk_update(width)
    sampler = RandPermGibbs(SliceSteppingOut.(width))
    return function (rng, logdensity, current)
        model = AbstractMCMC.LogDensityModel(SliceRiskTarget(logdensity, length(current)))
        # Dates and parents may have changed since the previous sweep.
        # The first step scores the current point, the second updates it.
        initial, state = AbstractMCMC.step(rng, model, sampler; initial_params=current)
        isfinite(initial.lp) || throw(ArgumentError("Slice sampling requires a finite starting log density"))
        transition, _ = AbstractMCMC.step(rng, model, sampler, state)
        return transition.params
    end
end

function slice_example()
    rng = MersenneTwister(72)
    pop = Population(DataFrame(id=1:3), ones(3, 3))
    obs = EventObservations{SIR}([-Inf, 1.0, 2.0], [3.0, 4.0, 5.0])
    unit(p, pop, i) = 1.0
    rf = RiskFunctions{SIR}((p, pop, i) -> 0.0, unit, (p, pop, i, j) -> p[1],
                            unit, (p, pop, i) -> p[1])
    fixed = UnivariateDistribution[]
    priors = RiskPriors{SIR}(fixed, fixed, [Exponential()], fixed, [Exponential()])
    mcmc = MCMC(obs, EventExtents{SIR}(0.5, 0.5), pop, [State_I, State_S, State_S], rf, priors)
    start!(rng, mcmc; attempts=10)
    iterate!(rng, mcmc, 500, SIRTimeGibbs(); risk_update=slice_risk_update(0.5), adapt_cov=0)
    return mcmc
end
