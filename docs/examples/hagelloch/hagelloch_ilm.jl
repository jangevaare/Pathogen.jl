# julia --project=docs "docs/examples/hagelloch/hagelloch_ilm.jl"
# A short API and likelihood check. See the Hagelloch notebook for full runs.
using CSV, DataFrames, Distances, Pathogen, Random
using Distributions

if !isdefined(@__MODULE__, :StudyTools)
    include("../study_tools.jl")
end

function hagelloch_problem(; family=TNILM, full=false)
    data = joinpath(@__DIR__, "data")
    risks = CSV.read(joinpath(data, "measles_hagelloch_1861_risk_factors.csv"), DataFrame)
    records = CSV.read(joinpath(data, "measles_hagelloch_1861_observations.csv"), DataFrame)
    # A small subset keeps the teaching run fast. A subset changes who
    # can infect whom. Use the entire roster for a scientific analysis.
    if !full
        risks, records = risks[1:16, :], records[1:16, :]
    end
    removed = [isnan(d) ? r + 4 : min(r + 4, d) for (r, d) in zip(records.rash, records.death)]
    onset = Float64.(records.prodrome)

    # Keep the notebook's definitions of household and classroom.
    points = eachrow(Matrix(select(risks, :x, :y)))
    distance = [euclidean(a, b) for a in points, b in points]
    same_class = [a == b && a != 0 for a in risks.class, b in risks.class]
    same_household = distance .== 0.0
    distance[same_household] .= Inf
    pop = Population(risks, tuple.(distance, same_class, same_household))

    function contact_rate(p, people, recipient, source, states, period)
        metres, classroom, household = people.distances[source, recipient]
        return p.scale * metres^(-p.exponent) + p.classroom * classroom + p.household * household
    end
    rates = SourceRates(RateFormula(:outside), LocalRate(contact_rate; states=false, period=false))
    disease = SEIR(rates, RateFormula(:progression), RateFormula(:recovery))
    # The first acquisition defines the start of the outbreak. The lower
    # bound accommodates the longest latent period and reporting delay.
    model = family(pop, disease; initial=fill(:S, length(onset)),
                   window=(minimum(onset) - 18, maximum(removed) + 1), conditioning=:first_event)
    cases = CaseReports(onset; delay=(0, 3), latency=(5, 14),
                        removals=removed, removal_delay=(0, 2))
    priors = (outside=Uniform(0, 0.1), scale=Uniform(0, 7), exponent=Uniform(0, 7),
              classroom=Uniform(), household=Uniform(), progression=Uniform(), recovery=Uniform())
    parameters = (outside=0.002, scale=0.2, exponent=1.8, classroom=0.01, household=0.1,
                  progression=0.1, recovery=0.12)
    return InferenceProblem(model; constraints=cases, priors, parameters)
end

function hagelloch_ilm(rng=MersenneTwister(4321); family=ILM, full=false, sweeps=100, chains=2)
    problem = hagelloch_problem(; family, full)
    questions = (ParameterValue(:household), ParameterValue(:classroom),
                 ParameterValue(:scale), ParameterValue(:exponent), IntroductionCount())
    fit = StudyTools.analyse(problem, questions; full, sweeps, chains,
        planning=MersenneTwister(4320), production=rng)
    return (; fit, cases=problem.constraints.reports, people=problem.model.population)
end

if abspath(PROGRAM_FILE) == @__FILE__
    display(posterior_estimates(hagelloch_ilm().fit))
end
