# julia --project=. "docs/examples/progression/severity_reports.jl"
using Pathogen, Random
using DataFrames, Distributions, Statistics
import Pathogen: simulate!

function severity_reports(rng=MersenneTwister(204);
                          ascertainment=(mild=0.25, severe=0.9, mean_delay=1.5), sweeps=500)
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
    fixed = MCMC(model, law, reports; parameters=ascertainment)
    uncertain = MCMC(model, law, reports;
        parameters=merge(ascertainment, (severe=0.9,)), priors=(severe=Beta(90, 10),))
    for fit in (fixed, uncertain)
        # Reconstruct paths from the observed reports and surveillance windows.
        start!(rng, fit; initializer=GuidedStart())
        iterate!(rng, fit, sweeps; moves=(ConditionalPath(), UpdateParameters()))
    end
    # This short run illustrates the fit specifications. Use longer chains
    # and check diagnostics before drawing conclusions about ascertainment.
    estimates = history_draws(uncertain, 1; burnin=1 + sweeps ÷ 2)
    println("Fixed severe ascertainment = ", ascertainment.severe)
    println("Short-run mean under the Beta(90, 10) prior = ", mean(estimates.severe))
    return (history=simulation.history, reports=reports, law=law, ascertainment=ascertainment,
            score=score, fixed=fixed, uncertain=uncertain)
end

if abspath(PROGRAM_FILE) == @__FILE__
    severity_reports()
end
