module VoyageReports

using Pathogen, CSV, Random
using DataFrames, Distributions
import Pathogen: DiseaseGraph, Transition

# Public counts from the CDC, in source order. See NOTICE.txt.
voyages() = CSV.read(joinpath(@__DIR__, "counts.csv"), DataFrame)

function totals(r)
    m = r.passenger_reports + r.crew_reports
    return m, r.passengers, r.crew
end

"""
Distribution of the number of passenger reports, conditional on the
combined count. A person reports at most once. Within each group,
reporting is independent with common odds. The example screen requires
either group to meet a percentage of its own denominator.
"""
function allocations(r; threshold=3, odds_ratio=1.0)
    m, a, b = totals(r)
    0 <= threshold <= 100 || throw(ArgumentError("Use a percentage from 0 to 100"))
    isfinite(odds_ratio) && odds_ratio > 0 || throw(ArgumentError("Use a positive odds ratio"))
    x = collect(max(0,m-b):min(m,a))
    logw = logpdf.(Hypergeometric(a,b,m), x) .+ x .* log(odds_ratio)
    w = exp.(logw .- maximum(logw))
    before = w ./ sum(w)
    included = (100 .* x .>= threshold*a) .| (100 .* (m .- x) .>= threshold*b)
    any(included) || throw(ArgumentError("No allocation meets this threshold"))
    # A second normalization can be important for very rare selections.
    v = exp.(logw[included] .- maximum(logw[included]))
    after = zeros(length(x))
    after[included] = v ./ sum(v)
    return DataFrame(passenger=x, crew=m .- x, higher=x .* b .> (m .- x) .* a,
                     included=included, before=before, after=after)
end

function compare(r; kwargs...)
    d = allocations(r; kwargs...)
    return (before=sum(d.before[d.higher]), after=sum(d.after[d.higher]),
            eligible=sum(d.before[d.included]))
end

# One voyage is one time unit. A jump is a first report, with no
# assumptions about who caused an infection or when infection occurred.
function model(r; crew_probability=0.02, odds_ratio=1.0)
    _, a, b = totals(r)
    0 < crew_probability < 1 || throw(ArgumentError("Use a probability between zero and one"))
    isfinite(odds_ratio) && odds_ratio > 0 || throw(ArgumentError("Use a positive odds ratio"))
    crew_odds = crew_probability / (1-crew_probability)
    passenger = (1:(a+b)) .<= a
    roster = Population(DataFrame(; passenger))
    rate = log1p.(crew_odds .* ifelse.(passenger,odds_ratio,1.0))
    g = DiseaseGraph([:unreported, :reported], [Transition(:report,:unreported,:reported)])
    return EpidemicModel(ILM, g, roster, fill(:unreported, a+b), (0,1), (report=rate,))
end

"""Draw one possible set of report times given the two recorded counts."""
function history(rng, r, process)
    _, a, b = totals(r)
    chosen = [randperm(rng, a)[1:r.passenger_reports]
              a .+ randperm(rng, b)[1:r.crew_reports]]
    events = Event[]
    for (id, i) in enumerate(chosen)
        # Invert the exponential CDF conditional on a report during (0, 1].
        h = process.rates.report[i]
        u = rand(rng)
        while iszero(u)
            u = rand(rng)
        end
        t = -log1p(u*expm1(-h)) / h
        push!(events, Event(id,i,:report,t))
    end
    return History(process.graph, process.initial, process.window, events)
end

end
