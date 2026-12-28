# julia --project=. "docs/examples/progression/severity_reports.jl"
using Pathogen, Random
using DataFrames, Distributions, Statistics
import Pathogen: DiseaseGraph, Transition, simulate!

function severity_reports(rng=MersenneTwister(204);
                          ascertainment=(mild=0.25, severe=0.9, mean_delay=1.5), sweeps=500)
    graph = DiseaseGraph([:susceptible, :mild_illness, :severe_illness, :recovered], [
        Transition(:mild_onset, :susceptible, :mild_illness; acquisition=true),
        Transition(:severe_onset, :susceptible, :severe_illness; acquisition=true),
        Transition(:mild_recovery, :mild_illness, :recovered),
        Transition(:severe_recovery, :severe_illness, :recovered),
    ]; infectious=[:mild_illness, :severe_illness])
    n = 20
    population = Population(DataFrame(id=1:n))
    rates = (mild_onset=0.25, severe_onset=0.15, mild_recovery=0.30, severe_recovery=0.10)
    model = EpidemicModel(ILM, graph, population, fill(:susceptible, n), (0, 8), rates)
    simulation = Simulation(model)
    simulate!(rng, simulation)

    # People 9–16 enter surveillance late and have a gap. People 17–20 have no coverage.
    coverage = Dict(i => (i <= 8 ? [(0.0, 8.0)] : [(1.0, 3.0), (5.0, 8.0)]) for i in 1:16)
    law = DelayedReports([:mild_onset, :severe_onset], coverage;
        delay=(history, onset, p) -> Exponential(p.mean_delay),
        detection=(history, onset, p) -> onset.transition == :severe_onset ? p.severe : p.mild,
        suppress_on=[:mild_recovery, :severe_recovery])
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
