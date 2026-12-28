module UncertainDates

using Pathogen, StableRNGs
using DataFrames, Distributions, Statistics
import Pathogen: DiseaseGraph

# A acquired infection on day 1 and remained infectious through day 3.
# B became exposed to both A and outside contacts from day 1 onwards.
function outbreak()
    graph = DiseaseGraph(SIR)
    pop = Population(DataFrame(name=["A","B"]))
    external(p,pop,i,states,period) = i == 1 || period == 2 ? 0.5 : 0.0
    pressure = SourceRates(external, [0.0 0.5; 0.0 0.0])
    model = EpidemicModel(TNILM,graph,pop,[:S,:S],(0,3),
                          (infection=pressure, removal=1.0); changes=[1.0])
    test = VisitSchedule([(2,3.0)]; sensitivity=1.0, specificity=1.0)
    return model,test
end

function fit_dates(; seed=176, sweeps=500)
    model,test = outbreak()
    fit = MCMC(model,test,[true]; hidden=[2])
    rng = StableRNG(seed)
    for u in (1.2,1.6,2.4,2.8)
        h = History(model.graph,model.initial,model.window,
                    [Event(1,1,:infection,1.0), Event(2,2,:infection,u)])
        start!(rng,fit; history=h)
    end
    # SIR and a perfect positive on day 3 fix B's event count.
    # Both possible sources give the same conditional distribution of u.
    iterate!(fit,sweeps; moves=(EventTimeGibbs(),ResampleSources()))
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
