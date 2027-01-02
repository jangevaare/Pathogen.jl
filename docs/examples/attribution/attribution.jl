# julia --project=. "docs/examples/attribution/attribution.jl"
using Pathogen, Random
using DataFrames, Statistics

if !isdefined(@__MODULE__, :StudyTools)
    include("../study_tools.jl")
end

function attribution(; full=false, sweeps=full ? 10_000 : 100)
    # C starts infectious. The two subsequent cases are exchangeable.
    pop = Population(DataFrame(name=["A", "B", "C"]))
    initial = [:S, :S, :I]
    window = (0.0, 3.0)
    weights = [0.0 99.0 0.0; 99.0 0.0 0.0; 1.0 1.0 0.0] # source rows
    disease = SI(SourceRates(0.0, weights))
    marginal = ILM(pop, disease; initial, window)
    joint = TNILM(pop, disease; initial, window)
    # The record identifies both cases and the two dates. It does not tell
    # us which date belongs to A. The entry case remains infectious.
    dates = UnorderedCaseDates([1, 2], [1.0, 2.0])
    known = Dict(3 => Event[])
    without_links = InferenceProblem(marginal; constraints=dates, fixed_paths=known)
    with_links = InferenceProblem(joint; constraints=dates, fixed_paths=known)

    # Condition on the two dates without specifying their order. An edge
    # from an initial episode uses ID zero. Keep order and source separate.
    function dated_history(model, earlier, later)
        events = [Event(1, earlier, :S => :I, 1.0), Event(2, later, :S => :I, 2.0)]
        return History(model, events)
    end
    c = EpisodeID(3, 0)
    scores = Float64[]
    for (earlier, later) in ((1, 2), (2, 1))
        h = dated_history(marginal, earlier, later)
        first_case, second_case = EpisodeID(earlier, 1), EpisodeID(later, 2)
        ll = logtarget(without_links, EpidemicState(h))
        conditional = source_probabilities(marginal, h)
        @assert conditional[second_case][first_case] ≈ 0.99
        for parent in (first_case, c)
            links = [Transmission(first_case, c), Transmission(second_case, parent)]
            state = EpidemicState(h; transmissions=links)
            push!(scores, logtarget(with_links, state))
        end
        @assert sum(exp.(scores[end-1:end] .- ll)) ≈ 1
    end
    probabilities = exp.(scores .- maximum(scores))
    probabilities ./= sum(probabilities)
    @assert probabilities ≈ [0.495, 0.005, 0.495, 0.005]
    display(DataFrame(earlier=["A", "A", "B", "B"], later_source=["A", "C", "B", "C"],
                      probability=probabilities))

    questions = (Before(1, 2), InfectedBy(2, 1), InfectedBy(1, 2))
    fit = StudyTools.analyse(without_links, questions; full, sweeps,
        planning=MersenneTwister(670), production=MersenneTwister(671))
    tn = StudyTools.analyse(with_links, questions; full, sweeps,
        planning=MersenneTwister(672), production=MersenneTwister(673))
    for analysis in (fit, tn)
        display(posterior_estimates(analysis))
    end
    draw = last(first(fit.markov_chains).draws)
    @assert draw.sources === nothing
    links = sample_sources(MersenneTwister(674), fit, draw)
    display(links)
    # This view is available because SI permits at most one episode.
    display(TransmissionNetwork(draw.history, links))
    return (marginal=fit, joint=tn, probabilities=probabilities)
end

if abspath(PROGRAM_FILE) == @__FILE__
    attribution()
end
