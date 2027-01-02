# Run sir_study() after loading this file. See docs/src/examples.md for setup.
using Pathogen, Random
using DataFrames, Distributions
import AbstractMCMC, LogDensityProblems
using SliceSampling: RandPermGibbs, SliceSteppingOut

if !isdefined(@__MODULE__, :StudyTools)
    include("../study_tools.jl")
end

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

function sir_problem()
    people = Population(DataFrame(id=1:3))
    rates = SourceRates(0.0, RateFormula(:contact) * ones(3, 3))
    process = SIR(rates, RateFormula(:recovery))
    model = TNILM(people, process; initial=[:I, :S, :S], window=(0, 6))
    cases = CaseReports([nothing, 1.0, 2.0]; delay=(0, 0.5),
                        removals=[3.0, 4.0, 5.0], removal_delay=(0, 0.5))
    return InferenceProblem(model; constraints=cases,
        parameters=(contact=0.5, recovery=0.2), priors=(contact=Exponential(), recovery=Exponential()))
end

function sir_study(problem=sir_problem(); full=false, sweeps=full ? 10_000 : 100)
    questions = (ParameterValue(:contact), ParameterValue(:recovery), InfectedBy(3, 2))
    return StudyTools.analyse(problem, questions; full, sweeps,
        planning=MersenneTwister(71), production=MersenneTwister(72))
end

# Advanced comparison. Keep the same reports and priors while replacing
# the update of the two rates with an external slice sampler.
function slice_example(problem=sir_problem(); sweeps=100)
    rng = MersenneTwister(73)
    fit = MCMC(problem)
    start!(rng, fit)
    iterate!(rng, fit, sweeps; risk_update=slice_risk_update(0.5))
    return fit
end
