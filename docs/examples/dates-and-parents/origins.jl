module OriginChoices

using Pathogen, StableRNGs
using DataFrames, Distributions, PhyloModels
import Pathogen: DiseaseGraph, replay

"""
    SwitchIntroductions(anchor, children, factor)

Try changing two introductions to infections from the same earlier case,
or the reverse. Choose these three people before fitting. Each has a
single acquisition in the SI example. The multiplier changes the inferred
clock when joining the two introductions to the earlier case. Keep other
source, date and parameter updates in the schedule.
"""
struct SwitchIntroductions
    anchor::Int
    children::NTuple{2,Int}
    factor::Float64
    function SwitchIntroductions(anchor, children, factor)
        ids = (anchor, children...)
        length(ids) == 3 && allunique(ids) || error("Choose three different people")
        c = Float64(factor)
        c > 0 && isfinite(c) && isfinite(inv(c)) || error("Use a positive clock multiplier")
        new(anchor, children, c)
    end
end

function alternative(move::SwitchIntroductions, problem, draw)
    links = draw.sources
    links === nothing && error("This move needs retained sources")
    haskey(problem.priors, :clock) || error("The clock needs a prior")
    # Find episode IDs in this draw, even after moving dates.
    function position(id)
        indices = findall(l -> l.child.individual == id, links)
        length(indices) == 1 || error("Expected one acquisition for person $id")
        return only(indices)
    end
    parent = links[position(move.anchor)].child
    pair = map(position, move.children)
    if all(i -> links[i].source === nothing, pair)
        origin, multiplier = parent, move.factor
    elseif all(i -> links[i].source == parent, pair)
        origin, multiplier = nothing, inv(move.factor)
    else
        return nothing
    end
    proposed = copy(links)
    for i in pair
        proposed[i] = Transmission(links[i].child, origin)
    end
    clock = draw.parameters.clock * multiplier
    isfinite(clock) && clock > 0 || return nothing
    p = merge(draw.parameters, (; clock))
    h = draw.history
    # Dates and paths stay fixed, so all their hard constraints still hold.
    score = replay(problem.model, h, p; sources=proposed, law=problem.law,
                   data=problem.data, priors=problem.priors)
    isfinite(sum(score)) || return nothing
    next = HistoryDraw(h, p, proposed, score)
    # The reverse edit divides by the same multiplier. With respect to
    # the clock itself, the absolute Jacobian of this edit is multiplier.
    return next, sum(score) - sum(draw.score) + log(multiplier)
end

function Pathogen.apply_move(rng, move::SwitchIntroductions, problem, draw, workspace)
    changed = alternative(move, problem, draw)
    changed === nothing && return draw
    next, logratio = changed
    return log(rand(rng)) < logratio ? next : draw
end

# A, B and C each acquire infection once. Only B and C are sampled.
function small_example(; outside=0.56, clock=0.15)
    outside > 0 && clock > 0 || error("Choose positive rates")
    graph = DiseaseGraph(SI)
    pop = Population(DataFrame(id=1:3))
    risk = SourceRates(outside, [0.0 0.8 0.4; 0.0 0.0 0.1; 0.0 0.0 0.0])
    samples = [SequenceSample(21, 2, 3.0, DNASeq("AA")),
               SequenceSample(13, 3, 3.5, DNASeq("AC"))]
    data = GeneticData(p -> JC69(p.clock), samples; root=-2.0)
    model = EpidemicModel(PhyloILM, graph, pop, fill(:S, 3), (0.0, 4.0),
                          (infection=risk,); genetics=data)
    events = [Event(22, 1, :infection, 0.5), Event(12, 2, :infection, 1.5),
              Event(6, 3, :infection, 2.5)]
    history = History(graph, model.initial, model.window, events)
    fit = MCMC(model; hidden=Int[], parameters=(; clock), priors=(clock=Gamma(2, 0.1),),
               substitution_parameters=(:clock,))
    sources = [Transmission(EpisodeID(e.individual, e.id), nothing) for e in events]
    start!(StableRNG(27), fit; history, sources)
    return fit
end

# Integrate the two-site likelihood against the Gamma prior, dropping
# factors shared by every tree. The last column sums to one.
function six_trees(; outside=0.56)
    outside > 0 || error("Choose a positive outside rate")
    evidence(d) = 1 + 2/(1 + 0.1*d)^2 - 3/(1 + 0.2*d)^2
    rows = DataFrame(source_B=String[], source_C=String[], days=Float64[], probability=Float64[])
    for (b, rb) in (("Outside", outside), ("A", 0.8))
        for (c, rc) in (("Outside", outside), ("A", 0.4), ("B", 0.1))
            split = c == "B" ? 2.5 : b == c == "A" ? 1.5 : -2.0
            days = (3.0 - split) + (3.5 - split)
            push!(rows, (b, c, days, rb * rc * evidence(days)))
        end
    end
    rows.probability ./= sum(rows.probability)
    return rows
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    using .OriginChoices
    println(OriginChoices.six_trees())
    fit = OriginChoices.small_example()
    move = OriginChoices.SwitchIntroductions(1, (2,3), 1.3)
    from = only(fit.markov_chains).current
    to, logratio = OriginChoices.alternative(move, fit.problem, from)
    back, backratio = OriginChoices.alternative(move, fit.problem, to)
    @assert back.sources == from.sources && backratio ≈ -logratio
    println("Probability of accepting both links to A from this start = ", min(1, exp(logratio)))
end
