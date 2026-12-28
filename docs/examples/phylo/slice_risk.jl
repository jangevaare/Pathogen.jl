# Run slice_example() after loading this file. See docs/src/examples.md for setup.
using Pathogen, Random
using DataFrames, Distributions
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

function slice_example(; sweeps=100)
    rng = MersenneTwister(72)
    people = Population(DataFrame(id=1:3))
    rates = SourceRates(0.0, RateFormula(:contact) * ones(3, 3))
    process = SIR(rates, RateFormula(:recovery))
    model = TNILM(people, process; initial=[:I, :S, :S], window=(0, 6))
    cases = CaseReports([nothing, 1.0, 2.0]; delay=(0, 0.5),
                        removals=[3.0, 4.0, 5.0], removal_delay=(0, 0.5))
    problem = InferenceProblem(model; constraints=cases,
        parameters=(contact=0.5, recovery=0.2), priors=(contact=Exponential(), recovery=Exponential()))
    fit = MCMC(problem)
    start!(rng, fit)
    iterate!(rng, fit, sweeps; risk_update=slice_risk_update(0.5))
    return fit
end
