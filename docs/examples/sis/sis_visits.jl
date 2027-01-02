# julia --project=. "docs/examples/sis/sis_visits.jl"
if !isdefined(@__MODULE__, :StudyTools)
    include("../study_tools.jl")
end

using Pathogen, Random, Statistics
using DataFrames
import Pathogen: simulate!

function sis_visits(rng=MersenneTwister(601); data_rng=MersenneTwister(618),
                    sweeps=20_000, warmup=500)
    T = log(4.0)

    # Check the one-person calculation before trying to estimate it.
    infectious = (1 - exp(-T)) / 2
    never = exp(-T / 2)
    negative = 0.9 * (1 - infectious) + 0.2 * infectious
    @assert negative ≈ 51/80
    @assert 0.2 * infectious / negative ≈ 2/17
    @assert 1 - 0.9 * never / negative ≈ 5/17
    @assert 0.9 * never / negative ≈ 12/17
    @assert infectious ≈ 3/8
    @assert never ≈ 1/2

    population = Population(DataFrame(id=[1]))
    one = ILM(population, SIS(0.5, 0.5); initial=[:S], window=(0, T))
    law = VisitSchedule([(1, T)]; sensitivity=0.8, specificity=0.9)
    questions = (EverInfected(1), InfectiousAt(1, T))
    single = InferenceProblem(HistoryObservations(one, law, [false]))
    fit = StudyTools.analyse(single, questions; production=rng, planning=MersenneTwister(600),
                             chains=4, sweeps, warmup)
    println("One negative test. Exact probabilities for ever and currently infected are ",
            5/17, " and ", 2/17)
    display(summary(fit))

    # At this point either person can affect the other's risk. Simulate a
    # separate population. The data stream is independent of the fit, so
    # changing warmup or rerunning inference need not change the observations.
    pair = [0.0 1.0; 1.0 0.0]
    disease = SIS(SourceRates(0.5, pair), 0.5)
    two = ILM(Population(DataFrame(id=[1, 2])), disease; initial=[:S, :S], window=(0, T))
    sim = simulate!(data_rng, Simulation(two))
    visits = [(1, T/3), (1, 2T/3), (1, T), (2, T/3), (2, T)]
    # Condition on an ignorable missed second visit. It cannot count as a negative.
    schedule(sens) = VisitSchedule(visits; missed=[false, true, false, false, false],
                                    sensitivity=sens, specificity=0.9)
    obs = observe(data_rng, sim, schedule(0.8))
    display(DataFrame(person=first.(visits), time=last.(visits), test=obs.data))

    # Person 2's path is known from another record. Withhold person 1's
    # complete path, including whether any acquisition occurred.
    known = collect(events_for(sim.history, 2))
    function fit_interaction(observations, seed)
        problem = InferenceProblem(observations; fixed_paths=Dict(2 => known))
        return StudyTools.analyse(problem, (questions..., InfectedBy(1, 2));
            planning=MersenneTwister(seed), production=MersenneTwister(seed + 1),
            chains=4, sweeps, warmup)
    end
    interaction = fit_interaction(obs, 602)
    println("Interacting SIS fit. Person 1 has unknown status.")
    display(summary(interaction))
    draws = history_draws(interaction, 1)
    println("Probability of recovery after an episode by the final visit = ",
            mean(draws.acquired .& .!draws.infectious))
    println("First acquisition and conditional sources for person 1")
    display(source_probabilities(interaction, 1))

    # Hold the realized observations fixed and change only the assumed sensitivity.
    alternative = fit_interaction(HistoryObservations(two, schedule(0.6), obs.data), 604)
    println("Sensitivity 0.6 on the same visits")
    display(summary(alternative))
    println("Withheld simulation truth for comparison")
    display(collect(events_for(sim.history, 1)))
    return (one=fit, interaction=interaction, alternative=alternative, observations=obs)
end

if abspath(PROGRAM_FILE) == @__FILE__
    sis_visits()
end
