module ContactSequences

using Pathogen, StableRNGs, LinearAlgebra
using DataFrames, PhyloModels

# A has two negative tests and missed a visit. B acquired at u.
# C was infectious at entry and remains so. C can infect A directly
# as well as B. A can recover and be infected again by B.
const stop = log(4.)
const u = 0.6762752085397787
const clock = 0.25
const ca = 0.25

if !isdefined(@__MODULE__, :StudyTools)
    include("../study_tools.jl")
end

function example(evidence=:match; sensitivity=0.8)
    evidence in (:one,:match,:different) || error("Choose :one, :match or :different")
    people = Population(DataFrame(name=["A","B","C"]))
    initial = [:S,:S,:I]
    pair = [0. 1. 0.; 1. 0. 0.; ca 0.25 0.]
    disease = SIS(SourceRates([0.5-ca, 0.25, 0.], pair), [0.5, 0.5, 0.])
    samples = [SequenceSample(2,2,stop,DNASeq("A"))]
    if evidence !== :one
        push!(samples,SequenceSample(3,3,stop,DNASeq(evidence === :match ? "A" : "G")))
    end
    model = PhyloILM(people, disease; initial, window=(0., stop),
                          genetics=GeneticData(JC69(clock),samples))
    visits = VisitSchedule([(1,stop/3),(1,2stop/3),(1,stop)];
                           missed=[false,true,false],sensitivity,specificity=0.9)
    known = Dict(2 => [Event(20, 2, :S => :I, u)], 3 => Event[])
    problem = InferenceProblem(model, visits, [false, missing, false]; fixed_paths=known)
    observed = History(model, [Event(20, 2, :S => :I, u)])
    questions = (EverInfected(1),InfectiousAt(1),
                 InfectedBy(2,1),InfectedBy(2,3))
    return (; problem, observed, questions)
end

function analyse(evidence=:match; full=false, sweeps=full ? 10_000 : 100, seed=520)
    study = example(evidence)
    return StudyTools.analyse(study.problem, study.questions; full, sweeps,
        planning=StableRNG(seed), production=StableRNG(seed + 1))
end

# Trace the actual episode that infected B. A later infection of A
# can have a different parent.
function intermediary(d)
    link = only(t for t in d.sources if t.child.individual == 2)
    parent = link.source
    (parent === nothing || parent.individual != 1) && return false
    return any(t -> t.child == parent && t.source !== nothing &&
                    t.source.individual == 3, d.sources)
end

# An independent calculation. The first three weights track A as
# never infected, infectious or susceptible again. The fourth follows
# the infections of A from C that could pass a related sequence to B.
function exact(evidence=:match; sensitivity=0.8)
    evidence in (:one,:match,:different) || error("Choose :one, :match or :different")
    negative = [0.9,1-sensitivity,0.9]
    # Before u include survival of B. The fourth coordinate also
    # discounts older acquisitions by exp(-2 * clock * elapsed).
    pre = [-1.  0.5  0.  ca;
            0. -2.   0.5 0.;
            0.  0.5 -1.  ca;
            0.  0.   0. -(2+2clock)]
    test = Diagonal([negative; 1-sensitivity])
    initial = [1. 0. 0. 0.]
    before = initial * exp(pre*(stop/3)) * test * exp(pre*(u-stop/3))
    # With B infectious the total rate of infection for A rises to 1.5.
    post = [-1.5 1.5 0.; 0. -0.5 0.5; 0. 1.5 -1.5]
    finish = exp(post*(stop-u)) * Diagonal(negative)
    # Relative to unrelated origins, the single-site JC69 likelihood
    # for a split at u is 1 + bonus.
    multiplier = evidence === :one ? 0 : evidence === :match ? 3 : -1
    bonus = multiplier*exp(-2clock*(stop-u))
    other = before[:,1:3] * finish
    direct = 0.25*(1+bonus) .* other
    from_a = (before[2] + bonus*before[4]) .* finish[2:2,:]
    through_a = (ca/0.5*before[2] + bonus*before[4]) * sum(finish[2,:])
    total = 0.25 .* other + direct + from_a
    z = sum(total)
    sites = evidence === :one ? 1 : 2
    log_normalizer = log(z) - 0.5*(stop-u) - sites*log(4)
    return (ever=1-total[1]/z,infectious=total[2]/z,from_A=sum(from_a)/z,
            from_C=sum(direct)/z,intermediary=through_a/z,log_normalizer=log_normalizer)
end

function estimate(evidence=:match; seed=524, particles=256, sensitivity=0.8, full=false)
    ex = example(evidence;sensitivity)
    # Only the schedule transfers to particle rejuvenation. The importance
    # sampler draws and weights fresh particles from the observed paths.
    plan = recommend(StableRNG(seed + 1), ex.problem, ex.questions...;
                     chains=full ? 4 : 2, pilot=StudyTools.pilot_budget(full))
    StudyTools.explain(plan)
    run = infer(StableRNG(seed), ex.problem, plan; algorithm=:smc,
                history=ex.observed, options=(; particles), sweeps=2)
    return (;run,questions=posterior_estimates(run),
            path=particle_estimate(intermediary,run),reference=exact(evidence;sensitivity))
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    for evidence in (:one,:match,:different)
        display(posterior_estimates(ContactSequences.analyse(evidence)))
        result = ContactSequences.estimate(evidence)
        println(evidence, "    C → A → B  ",result.path)
        println("Exact    ",result.reference)
        display(result.questions)
        display(result.run.stages)
    end
end
