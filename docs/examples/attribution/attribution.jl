# julia --project=. "docs/examples/attribution/attribution.jl"
using Pathogen, Random
using DataFrames, Statistics
import Pathogen: DiseaseGraph, replay

function attribution(rng=MersenneTwister(671); sweeps=5000)
    # C starts infectious. The two subsequent cases are exchangeable.
    graph = DiseaseGraph(SI)
    pop = Population(DataFrame(name=["A", "B", "C"]))
    initial = [:S, :S, :I]
    window = (0.0, 3.0)
    weights = [0.0 99.0 0.0; 99.0 0.0 0.0; 1.0 1.0 0.0] # source rows
    rates = (infection=SourceRates(0.0, weights),)
    marginal = EpidemicModel(ILM, graph, pop, initial, window, rates)
    joint = EpidemicModel(TNILM, graph, pop, initial, window, rates)

    # Condition on the two dates without specifying their order. An edge
    # from an initial episode uses ID zero. Keep order and source separate.
    c = EpisodeID(3, 0)
    scores = Float64[]
    for (earlier, later) in ((1, 2), (2, 1))
        h = History(graph, initial, window, [Event(1, earlier, :infection, 1.0),
                                             Event(2, later, :infection, 2.0)])
        first_case, second_case = EpisodeID(earlier, 1), EpisodeID(later, 2)
        ll = sum(replay(marginal, h))
        conditional = source_probabilities(marginal, h)
        @assert conditional[second_case][first_case] ≈ 0.99
        for parent in (first_case, c)
            links = [Transmission(first_case, c), Transmission(second_case, parent)]
            push!(scores, sum(replay(joint, h; sources=links)))
        end
        @assert sum(exp.(scores[end-1:end] .- ll)) ≈ 1
    end
    probabilities = exp.(scores .- maximum(scores))
    probabilities ./= sum(probabilities)
    @assert probabilities ≈ [0.495, 0.005, 0.495, 0.005]
    display(DataFrame(earlier=["A", "A", "B", "B"], later_source=["A", "C", "B", "C"],
                      probability=probabilities))

    # An exchange preserves the two unordered dates. Start the chains
    # in opposite orders and retain sources only in the TN fit.
    function fit_orders(model)
        fit = MCMC(model; hidden=[1, 2])
        for (earlier, later) in ((1, 2), (2, 1), (1, 2), (2, 1))
            h = History(graph, initial, window, [Event(1, earlier, :infection, 1.0),
                                                Event(2, later, :infection, 2.0)])
            start!(rng, fit; history=h)
        end
        iterate!(fit, sweeps; moves=(SwapPaths(),))
        return fit
    end
    fit, tn = fit_orders(marginal), fit_orders(joint)
    for analysis in (fit, tn)
        rows = history_draws(analysis, 1)
        println("P(A first) = ", mean(rows.first_time .== 1.0))
        display(source_probabilities(analysis, 1))
    end
    draw = last(first(fit.markov_chains).draws)
    @assert draw.sources === nothing
    links = sample_sources(rng, fit, draw)
    display(links)
    # This view is available because SI permits at most one episode.
    display(TransmissionNetwork(draw.history, links))
    return (marginal=fit, joint=tn)
end

if abspath(PROGRAM_FILE) == @__FILE__
    attribution()
end
