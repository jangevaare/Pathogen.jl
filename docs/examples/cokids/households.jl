module CoKids

using Pathogen, CSV, StableRNGs
using DataFrames, Distributions, Statistics
import Pathogen: DiseaseGraph, Transition, simulate!

# Optional check using data/data_finalsize_stan_05072022 from the
# original release. Only eight grouped counts accompany this example.
function regroup(file)
    counts = Dict((group,k) => 0 for group in ("child","adult") for k in 0:3)
    for r in CSV.File(file)
        r.a1+r.n1 == r.a3+r.n3 == 2 && r.a2+r.n2 == 0 || continue
        r.a1+r.a3 == 1 || continue
        group = r.a1 == 1 ? "child" : "adult"
        counts[(group,r.j1+r.j3)] += 1
    end
    for r in CSV.File(joinpath(@__DIR__, "households.csv"))
        @assert counts[(r.primary,r.secondary)] == r.households
    end
    return counts
end

function observed(group)
    rows = CSV.read(joinpath(@__DIR__,"households.csv"), DataFrame)
    n = rows.households[rows.primary .== group]
    length(n) == 4 || throw(ArgumentError("Choose child or adult"))
    return n
end

# A pointwise exact binomial confidence interval.
function interval(hits, n)
    lo = hits == 0 ? 0.0 : quantile(Beta(hits,n-hits+1),0.025)
    hi = hits == n ? 1.0 : quantile(Beta(hits+1,n-hits),0.975)
    return (lo,hi)
end

const age = ["child","child","adult","adult"]
function rates(; adult=0.13, relative=2.4, among_children=0.97)
    W = zeros(4,4)
    for i in 1:4, j in 1:4
        i == j && continue
        W[j,i] = age[j] == "adult" ? adult :
                 age[i] == "child" ? among_children : adult*relative
    end
    W
end

# One time unit is a mean infectious period. All stages are infectious.
function model(group; stages=50, W=rates())
    primary = findfirst(==(group),age)
    primary === nothing && throw(ArgumentError("Choose child or adult"))
    stages > 0 || throw(ArgumentError("Use at least one infectious stage"))
    phases = [Symbol("infectious",k) for k in 1:stages]
    steps = [Symbol("leave",k) for k in 1:stages]
    edges = [Transition(:acquire,:S,first(phases); acquisition=true)]
    for k in 1:stages
        next = k == stages ? :removed : phases[k+1]
        push!(edges,Transition(steps[k],phases[k],next))
    end
    graph = DiseaseGraph([:S; phases; :removed],edges; infectious=phases)
    initial = fill(:S,4)
    initial[primary] = first(phases)
    parameters = NamedTuple{(:acquire,steps...)}((SourceRates(0.0,W),fill(Float64(stages),stages)...))
    pop = Population(DataFrame(person=1:4,age=age))
    EpidemicModel(TNILM, graph, pop, initial, (0,100), parameters)
end

function household(rng, m)
    sim = simulate!(rng, Simulation(m))
    # Check for the end of the household outbreak at the finite cutoff.
    @assert all(i -> state_at(sim.history,i,100) in (:S,:removed), 1:4)
    sim
end

# Probability of avoiding contact from one infectious source. Add the
# rates to all recipients in the set before integrating over its duration.
escape(rate, stages) = exp(-stages*log1p(rate/stages))

# Enumerate final sets for four people independently of the simulator.
function expected(group; stages=50, W=rates())
    primary = findfirst(==(group),age)
    primary === nothing && throw(ArgumentError("Choose child or adult"))
    stages > 0 || throw(ArgumentError("Use at least one infectious stage"))
    sets = [[i for i in 1:4 if mask[i]] for mask in Iterators.product(fill((false,true),4)...)
            if mask[primary]]
    sort!(sets; by=length)
    prob = zeros(length(sets))
    totals = zeros(4)
    for (i,B) in enumerate(sets)
        outsiders = setdiff(1:4,B)
        avoid = [escape(sum(W[j,outsiders]),stages) for j in 1:4]
        # If nobody in B can contact anyone outside B, the final set
        # A is inside B. People in B but outside A were never infected.
        prob[i] = prod(avoid[B])
        for j in 1:i-1
            A = sets[j]
            issubset(A,B) && (prob[i] -= prob[j] * prod(avoid[setdiff(B,A)]))
        end
        totals[length(B)] += prob[i]
    end
    @assert sum(totals) ≈ 1 && minimum(totals) >= -1e-12
    totals
end

function table(group; stages=50)
    n = observed(group)
    lohi = interval.(n,sum(n))
    DataFrame(secondary=0:3, households=n, fraction=n/sum(n),
              lower=first.(lohi), upper=last.(lohi), model=expected(group; stages))
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    for age in ("child","adult")
        display(CoKids.table(age))
        display(CoKids.household(CoKids.StableRNG(901), CoKids.model(age)).history)
    end
end
