module ContactMeasures

if !isdefined(@__MODULE__, :StudyTools)
    include("../study_tools.jl")
end

using Pathogen, CSV, StableRNGs, Statistics
using DataFrames, Distributions

# Each row is an unordered pair, observed over the same three days.
observed() = CSV.read(joinpath(@__DIR__, "pairs.csv"), DataFrame)

function weights()
    records = observed()
    counts, seconds = zeros(6,6), zeros(6,6)
    for r in eachrow(records)
        i, j = r.first_id, r.second_id
        @assert i < j && counts[i,j] == 0
        counts[i,j] = counts[j,i] = r.encounters
        seconds[i,j] = seconds[j,i] = r.seconds
    end
    @assert sum(counts) == 2*1365 && sum(seconds) == 2*63360
    # Give an average pair weight one under each measure.
    return (counts=counts ./ mean(records.encounters),
            duration=seconds ./ mean(records.seconds))
end

# The contacts are measured. The cases and their dates are invented.
function outbreak()
    pop = Population(DataFrame(label=collect('A':'F')))
    c, d = weights()
    risk = RateFormula(:x)*c + RateFormula(:y)*d
    disease = SIR(SourceRates(0., risk), 0.5)
    model = ILM(pop, disease; initial=[:S, :S, :S, :S, :I, :S], window=(0, 5))
    h = History(model, [
        Event(1,6,:S => :I,1), Event(2,1,:S => :I,2),
        Event(3,5,:I => :R,3), Event(4,6,:I => :R,4), Event(5,1,:I => :R,5)
    ])
    return model,h
end

function compare()
    model,h = outbreak()
    rows = DataFrame(count_share=Float64[], from_E=Float64[], loglik=Float64[])
    for q in (0.,0.5,1.)
        p = (x=0.1*q, y=0.1*(1-q))
        sources = source_probabilities(model,h,p)[EpisodeID(1,2)]
        problem = InferenceProblem(model; parameters=p)
        score = loglikelihood(problem, EpidemicState(h))
        push!(rows, (q, sources[EpisodeID(5,0)], score))
    end
    return rows
end

# Integrate the two Gamma rates for the fixed example. Include every
# susceptible person in the exposure, even those who escape infection.
function exact(a=1., b=1.)
    c,d = weights()
    at_risk_until = [2,5,5,5,0,1]
    function exposure(w)
        sum(w[j,i] * clamp(at_risk_until[i] - start,0,3)
            for (j,start) in ((5,0),(6,1),(1,2)) for i in 1:6)
    end
    rx,ry = 20 + exposure(c), 20 + exposure(d)
    first_x,first_y = c[5,6],d[5,6]
    function contribution(j)
        first_x*c[j,1]*a*(a+1)/rx^2 +
        (first_x*d[j,1] + first_y*c[j,1])*a*b/(rx*ry) +
        first_y*d[j,1]*b*(b+1)/ry^2
    end
    return contribution(5)/(contribution(5)+contribution(6))
end

function fit_rates(a=1., b=1.; draws=1000, seed=1634)
    model,h = outbreak()
    priors = (x=Gamma(a,0.05), y=Gamma(b,0.05))
    problem = InferenceProblem(model; fixed_paths=h, parameters=(x=0.05, y=0.05), priors)
    fit = StudyTools.analyse(problem, (InfectedBy(1, 5),); chains=4, sweeps=draws,
                             planning=StableRNG(seed - 1), production=StableRNG(seed))
    plan = fit.plan
    return fit,plan
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    using Pathogen
    display(ContactMeasures.compare())
    fit,plan = ContactMeasures.fit_rates()
    display(posterior_estimates(fit,plan))
    println("Integrated probability for E ",ContactMeasures.exact())
end
