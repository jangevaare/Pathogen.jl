using Pathogen, CSV, DataFrames, Distances, Distributions, Random

if !isdefined(@__MODULE__, :StudyTools)
    include("../study_tools.jl")
end

function inspections_problem(; full=false)
    plants = CSV.read(joinpath(@__DIR__, "plant_locations.csv"), DataFrame)
    records = CSV.read(joinpath(@__DIR__, "infection_observations.csv"), DataFrame; header=false)
    detected = records[:, 1]
    # The first two inspections establish the infectious plants at entry.
    # A later positive inspection locates acquisition between visits.
    included = full ? eachindex(detected) : findall(i -> i <= 30 || detected[i] <= 42, eachindex(detected))
    plants, detected = plants[included, :], detected[included]
    coordinates = Matrix(select(plants, :x, :y))
    people = Population(plants, pairwise(Euclidean(), coordinates; dims=1))
    initial = [day <= 42 ? :I : :S for day in detected]
    onsets = [day > 42 ? day : nothing for day in detected]
    cases = CaseReports(onsets; delay=(0, 14))
    function contact_rate(p, people, recipient, source, states, period)
        return p.scale * people.distances[source, recipient]^(-p.exponent)
    end
    rates = SourceRates(0.0, LocalRate(contact_rate; states=false, period=false))
    model = ILM(people, SI(rates); initial, window=(42, 98))
    return InferenceProblem(model; constraints=cases,
        parameters=(scale=0.001, exponent=1.0), priors=(scale=Gamma(1, 0.5), exponent=Gamma(1, 1)))
end

function inspections(rng=MersenneTwister(621); full=false, sweeps=100, chains=2)
    problem = inspections_problem(; full)
    questions = (ParameterValue(:scale), ParameterValue(:exponent))
    fit = StudyTools.analyse(problem, questions; full, sweeps, chains,
        planning=MersenneTwister(620), production=rng)
    return (; fit, people=problem.model.population, cases=problem.constraints.reports)
end
