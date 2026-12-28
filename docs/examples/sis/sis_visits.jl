# julia --project=. "docs/examples/sis/sis_visits.jl"
using Pathogen, Random, Statistics
using DataFrames
import Pathogen: DiseaseGraph, Transition, simulate!

function sis_visits(rng=MersenneTwister(601); data_rng=MersenneTwister(618),
                    sweeps=20_000, warmup=500)
    T = log(4.0)
    graph = DiseaseGraph([:S, :I], [
        Transition(:acquire, :S, :I; acquisition=true),
        Transition(:recover, :I, :S)
    ]; infectious=[:I])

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

    # Disperse the four starts across zero, one and two acquisitions.
    # IDs of known events remain unchanged throughout the fit.
    function start_paths!(fit, model, known=Event[])
        for times in ((), (0.7T,), (0.1T, 0.4T), (0.2T, 0.3T, 0.8T))
            events = copy(known)
            offset = isempty(known) ? 0 : maximum(e.id for e in known)
            for (k, t) in enumerate(times)
                push!(events, Event(offset + k, 1, isodd(k) ? :acquire : :recover, t))
            end
            start!(rng, fit; history=History(graph, model.initial, model.window, events))
        end
    end

    population = Population(DataFrame(id=[1]))
    one = EpidemicModel(ILM, graph, population, [:S], (0, T),
                        (acquire=0.5, recover=0.5))
    law = VisitSchedule([(1, T)]; sensitivity=0.8, specificity=0.9)
    fit = MCMC(one, law, [false])
    start_paths!(fit, one)
    iterate!(fit, warmup; moves=(ResamplePath(),))
    iterate!(fit, sweeps; moves=(ResamplePath(),))
    println("One negative test. Exact probabilities for ever and currently infected are ",
            5/17, " and ", 2/17)
    display(summary(fit; burnin=warmup+1))

    # At this point either person can affect the other's risk. Simulate a
    # separate population. The data stream is independent of the fit, so
    # changing warmup or rerunning inference need not change the observations.
    pair = [0.0 1.0; 1.0 0.0]
    two = EpidemicModel(ILM, graph, Population(DataFrame(id=[1, 2])),
                         [:S, :S], (0, T), (acquire=SourceRates(0.5, pair), recover=0.5))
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
    function fit_interaction(observations)
        chain = MCMC(observations; hidden=[1])
        start_paths!(chain, two, known)
        # Person 2's known jumps and time at risk inform person 1's path.
        moves = (ConditionalPath(1),)
        iterate!(chain, warmup; moves=moves)
        iterate!(chain, sweeps; moves=moves)
        return chain
    end
    interaction = fit_interaction(obs)
    println("Interacting SIS fit. Person 1 has unknown status.")
    display(summary(interaction; burnin=warmup+1))
    draws = history_draws(interaction, 1; burnin=warmup+1)
    println("Probability of recovery after an episode by the final visit = ",
            mean(draws.acquired .& .!draws.infectious))
    println("First acquisition and conditional sources for person 1")
    display(source_probabilities(interaction, 1; burnin=warmup+1))

    # Hold the realized observations fixed and change only the assumed sensitivity.
    alternative = fit_interaction(HistoryObservations(two, schedule(0.6), obs.data))
    println("Sensitivity 0.6 on the same visits")
    display(summary(alternative; burnin=warmup+1))
    println("Withheld simulation truth for comparison")
    display(collect(events_for(sim.history, 1)))
    return (one=fit, interaction=interaction, alternative=alternative, observations=obs)
end

if abspath(PROGRAM_FILE) == @__FILE__
    sis_visits()
end
