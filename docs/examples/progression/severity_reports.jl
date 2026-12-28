# julia --project=. "docs/examples/progression/severity_reports.jl"
using Pathogen, Random
using DataFrames, Distributions, Statistics
import Pathogen: simulate!

if !isdefined(@__MODULE__, :StudyTools)
    include("../study_tools.jl")
end

function severity_reports(rng=MersenneTwister(204);
                          ascertainment=(mild=0.25, severe=0.9, mean_delay=1.5), full=false, sweeps=full ? 10_000 : 100)
    disease = DiseaseProcess(:susceptible, :mild_illness, :severe_illness, :recovered;
                             infectious=[:mild_illness, :severe_illness])
    disease[:susceptible, :mild_illness] = Acquisition(0.25)
    disease[:susceptible, :severe_illness] = Acquisition(0.15)
    disease[:mild_illness, :recovered] = 0.30
    disease[:severe_illness, :recovered] = 0.10
    n = 20
    population = Population(DataFrame(id=1:n))
    model = ILM(population, disease; initial=fill(:susceptible, n), window=(0, 8))
    simulation = Simulation(model)
    simulate!(rng, simulation)

    # People 9–16 enter surveillance late and have a gap. People 17–20 have no coverage.
    coverage = Dict(i => (i <= 8 ? [(0.0, 8.0)] : [(1.0, 3.0), (5.0, 8.0)]) for i in 1:16)
    function detection(history, onset, parameters)
        illness = transition(history.graph, onset.transition).to
        return illness == :severe_illness ? parameters.severe : parameters.mild
    end
    onsets = [:susceptible => :mild_illness, :susceptible => :severe_illness]
    recoveries = [:mild_illness => :recovered, :severe_illness => :recovered]
    law = DelayedReports(onsets, coverage; detection, suppress_on=recoveries,
                         delay=(history, onset, p) -> Exponential(p.mean_delay))
    reports = observe(rng, simulation.history, law, ascertainment)
    score = observation_loglikelihood(simulation.history, law, reports, ascertainment)
    @assert isfinite(score)
    display(DataFrame(individual=[r.individual for r in reports], time=[r.time for r in reports]))
    println("Observation log likelihood given the simulated history = ", score)

    # Without priors, the supplied reporting parameters stay fixed. The second
    # fit estimates severe ascertainment under an informative Beta prior.
    known = InferenceProblem(HistoryObservations(model, law, reports); parameters=ascertainment)
    estimated = InferenceProblem(HistoryObservations(model, law, reports);
        parameters=merge(ascertainment, (severe=0.9,)), priors=(severe=Beta(90, 10),))
    # For the same person without surveillance, how often did illness occur?
    illness = EverInfected(17)
    fixed = StudyTools.analyse(known, (illness,); full, sweeps,
        planning=MersenneTwister(205), production=MersenneTwister(206))
    uncertain = StudyTools.analyse(estimated, (illness, ParameterValue(:severe)); full, sweeps,
        planning=MersenneTwister(207), production=MersenneTwister(208))
    display(posterior_estimates(fixed))
    display(posterior_estimates(uncertain))
    return (history=simulation.history, reports=reports, law=law, ascertainment=ascertainment,
            score=score, fixed=fixed, uncertain=uncertain)
end

if abspath(PROGRAM_FILE) == @__FILE__
    severity_reports()
end
