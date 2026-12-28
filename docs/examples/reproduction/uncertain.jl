module UncertainDates

if !isdefined(@__MODULE__, :StudyTools)
    include("../study_tools.jl")
end

using Pathogen, StableRNGs
using DataFrames, Distributions, Statistics

# A acquired infection on day 1 and remained infectious through day 3.
# B became exposed to both A and outside contacts from day 1 onwards.
function outbreak()
    pop = Population(DataFrame(name=["A","B"]))
    external(p,pop,i,states,period) = i == 1 || period == 2 ? 0.5 : 0.0
    pressure = SourceRates(external, [0.0 0.5; 0.0 0.0])
    model = TNILM(pop, SIR(pressure, 1.0); initial=[:S, :S], window=(0, 3), changes=[1.0])
    test = VisitSchedule([(2,3.0)]; sensitivity=1.0, specificity=1.0)
    return model,test
end

function fit_dates(; seed=176, sweeps=500)
    model,test = outbreak()
    records = HistoryObservations(model, test, [true])
    known = Dict(1 => [Event(1, 1, :S => :I, 1.0)])
    problem = InferenceProblem(records; fixed_paths=known)
    fit = StudyTools.analyse(problem, (InfectionDate(2), InfectedBy(2, 1));
        chains=4, sweeps, planning=StableRNG(seed - 1), production=StableRNG(seed))
    return fit
end

function summaries(fit)
    rt = estimate_Rt(fit,0:3,Exponential(1.0); window=2, prior=Gamma(1,1))
    cohorts = cohort_reproduction(fit,0:3; cutoff=3)
    return rt,cohorts
end

# Exact mixture mean for the window (1,3]. Integrate the conditional
# mean over the date and over B's two equally likely sources.
function exact_mean()
    b = 3-exp(-2)
    return 0.75/b * log((b*exp(2)-1)/(b-1))
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    fit = UncertainDates.fit_dates()
    rt,cohorts = UncertainDates.summaries(fit)
    display(rt)
    display(cohorts)
    println("Mean for the second window after exact integration ",UncertainDates.exact_mean())
end
