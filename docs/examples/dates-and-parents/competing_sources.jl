module CompetingSources

if !isdefined(@__MODULE__, :StudyTools)
    include("../study_tools.jl")
end

using Pathogen, StableRNGs, SparseArrays
using DataFrames, PhyloModels

# C and D are sampled 1.5 and 2 days after their lineages split if they
# share a parent. Otherwise their ancestral bases are independent.
function example(scenario=:local; sites=8, clock=0.02, chains=4, seed=861)
    sites > 0 && clock > 0 || throw(ArgumentError("Choose positive sites and clock"))
    factor = (1 + 3exp(-3.5clock))^sites
    isfinite(factor) || throw(ArgumentError("Use fewer matching sites"))
    if scenario === :local
        # A and B are two equally plausible sources present at entry.
        people = ["A", "B", "C", "D"]
        initial = [:I, :I, :S, :S]
        pair = zeros(4, 4)
        pair[1:2,3:4] .= 1
        spark = 0.
        parent_a = EpisodeID(1,0)
        alternative = EpisodeID(2,0)
        events = Event[]
        probability = factor/(2*(factor + 1))
    elseif scenario === :outside
        # We choose the local pressure to give the two explanations
        # equal posterior weight. This is a stress test for a sampler.
        people = ["A", "C", "D"]
        initial = [:S, :S, :S]
        pair = zeros(3, 3)
        pair[1,2:3] .= 1/sqrt(factor)
        spark = 1.
        parent_a = EpisodeID(1,1)
        alternative = nothing
        events = [Event(1,1,:S => :I,0.5)]
        probability = 1/(2 + 2/sqrt(factor))
    else
        throw(ArgumentError("Choose :local or :outside"))
    end

    c, d = length(initial)-1, length(initial)
    push!(events, Event(c,c,:S => :I,1.5), Event(d,d,:S => :I,2.5))
    bases = DNASeq(repeat("A",sites))
    samples = [SequenceSample(11,c,3.,bases), SequenceSample(22,d,3.5,bases)]
    population = Population(DataFrame(name=people))
    disease = SI(SourceRates(spark, pair))
    model = PhyloILM(population, disease; initial, window=(0., 4.),
                     genetics=GeneticData(JC69(clock), samples))
    history = History(model, events)
    fit = MCMC(model; fixed_paths=history)
    rng = StableRNG(seed)
    for i in 1:chains
        source = isodd(i) ? parent_a : alternative
        links = [Transmission(EpisodeID(e.individual,e.id), e.individual == 1 ? nothing : source)
                 for e in history]
        start!(rng, fit; history, sources=links)
    end
    return (; fit, history, c, d, parent_a, alternative, factor, probability)
end

function both_from_a(draw)
    return count(t -> t.source !== nothing && t.source.individual == 1, draw.sources) == 2
end

# Leave the history of A unknown. The two recipients still have known
# acquisition dates. A can infect them only after becoming infected.
function contact(; rate=0.2, contacts::Int=0)
    isfinite(rate) && rate > 0 || throw(ArgumentError("Use a positive finite rate"))
    contacts >= 0 || throw(ArgumentError("Use a nonnegative number of additional contacts"))
    factor = (1+3exp(-3.5 * 0.02))^8
    s = 1/sqrt(factor)
    # Split each recipient's background rate of one among outside and
    # a separate set of infectious contacts. Only A can infect both.
    names = ["A","C","D"]
    append!(names, ["$case-$i" for case in ("C","D") for i in 1:contacts])
    pop = Population(DataFrame(name=names))
    n = length(names)
    pair = spzeros(n,n)
    pair[1,2:3] .= s
    share = 1/(contacts+1)
    for j in 1:contacts
        pair[3+j,2] = share
        pair[3+contacts+j,3] = share
    end
    disease = SI(SourceRates([rate; share; share; zeros(2contacts)], pair))
    bases = DNASeq(repeat("A",8))
    samples = [SequenceSample(11,2,3.,bases),SequenceSample(22,3,3.5,bases)]
    initial = [fill(:S,3); fill(:I,2contacts)]
    model = PhyloILM(pop, disease; initial, window=(0., 4.),
                     genetics=GeneticData(JC69(0.02), samples))
    history = History(model, [Event(2, 2, :S => :I, 1.5), Event(3, 3, :S => :I, 2.5)])
    fixed_paths = Dict(i => collect(events_for(history, i)) for i in 2:n)
    fit = MCMC(model; fixed_paths)
    plan = recommend(StableRNG(440), fit, EverInfected(1); chains=2, pilot=StudyTools.pilot_budget())
    return (;fit,history,plan)
end

early(draw) = any(e -> e.time < 1.5,acquisitions(draw.history,1))

# Integrate over the unobserved acquisition time of A. The probabilities
# below include the chance C and D escaped infection up to their dates.
function contact_exact(; rate=0.2)
    isfinite(rate) && rate > 0 || throw(ArgumentError("Use a positive finite rate"))
    u, v, stop = 1.5, 2.5, 4.
    factor = (1+3exp(-3.5 * 0.02))^8
    s = 1/sqrt(factor)
    integral(r,l,h) = iszero(r) ? h-l : exp(-r*l) * (-expm1(-r*(h-l)) / r)
    first = rate * exp(-s*(u+v)) * integral(rate-2s,0.,u)
    middle = rate * exp(-s*v) * integral(rate-s,u,v)
    last = exp(-rate*v)  # includes no acquisition by the end
    epidemic = (1+s)^2 * first + (1+s) * middle + last
    # Only the assignment in which A infected both recipients changes
    # the relative probability of their eight matching bases.
    extra = s^2 * (factor-1) * first
    total = epidemic + extra
    return (early_without_sequences=(1+s)^2 * first / epidemic,
            early=((1+s)^2 * first + extra) / total,
            both=s^2 * factor * first / total, ever=-expm1(-rate*stop-log(total)),
            log_normalizer=log(total)-u-v-8log(16))
end

# Check the evidence for each of the four assignments. All dates
# and risks are fixed here, so those terms are common to all four trees.
function check(ex)
    scores = Float64[]
    for a in (ex.parent_a, ex.alternative), b in (ex.parent_a, ex.alternative)
        links = [Transmission(EpisodeID(e.individual,e.id),
                              e.individual == ex.c ? a : e.individual == ex.d ? b : nothing)
                 for e in ex.history]
        push!(scores, logtarget(ex.fit, EpidemicState(ex.history; transmissions=links)))
    end
    weights = exp.(scores .- maximum(scores))
    @assert isapprox(weights[1]/sum(weights),ex.probability)
    return weights ./ sum(weights)
end

# Sum the four possibilities both when weighting each particle and
# when estimating whether the two recipients share a source.
function summed(ex; seed=443, particles=32)
    group = ResampleSources((ex.c,ex.d))
    result = annealed_smc(StableRNG(seed), ex.fit; history=ex.history,
                          particles, sweeps=0, source_block=group)
    return particle_estimate(both_from_a, result; source_block=group)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    using .CompetingSources, Pathogen, StableRNGs
    for scenario in (:local,:outside)
        ex = CompetingSources.example(scenario)
        println(scenario, "   ", CompetingSources.check(ex))
        println("Both infected by A   ", CompetingSources.summed(ex).estimate)
        pilot = tune_transmission(StableRNG(861), ex.fit; warmup=16, sweeps=32)
        run = TemperedMCMC(StableRNG(862),ex.fit,pilot.plan;swap_every=2)
        iterate!(run,50;save_every=0)
        iterate!(run,200)
        println(tempering_diagnostics(run).exchanges)
        println(transmission_diagnostics(run.cold).chains)
    end
    contact = CompetingSources.contact()
    group = ResampleSources((2,3))
    weighted = annealed_smc(StableRNG(441), contact.fit, contact.plan; history=contact.history,
                            particles=256, sweeps=2, source_block=group)
    println("Unknown date of A   ", CompetingSources.contact_exact())
    println("Before C   ", particle_estimate(CompetingSources.early, weighted).estimate)
    println("Both from A   ", particle_estimate(CompetingSources.both_from_a, weighted;
                                               source_block=group).estimate)
end
