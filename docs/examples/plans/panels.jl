module PanelStudy

using Pathogen, StableRNGs, Statistics
import MCMCDiagnosticTools as Diagnostics

# Each source shares a fraction of its contacts among three housemates.
# The remaining contacts are spread across everyone else.
function contacts(n, home)
    weights = zeros(n,n)
    for i in 1:n, j in 1:n
        j == i && continue
        same = div(i-1,4) == div(j-1,4)
        weights[j,i] = (same ? home/3 : 0.0) + (1-home)/(n-1)
    end
    weights
end

function panel(; seed=815301, n=24, course=:SIS, days=18, every=3,
               contact_ratio=2.4, outside=0.008, home=0.0, assumed_home=home,
               sensitivity=0.94, assumed_sensitivity=sensitivity, high_entry=false)
    n >= 8 && n % 4 == 0 || throw(ArgumentError("Use at least two households of four"))
    0 <= home <= 1 && 0 <= assumed_home <= 1 || throw(ArgumentError("Invalid contact fraction"))
    course in (:SIS,:SEIRS) || throw(ArgumentError("Use :SIS or :SEIRS for this exercise"))
    every in (3,9) && days >= every || throw(ArgumentError("Use visits every 3 or 9 days"))
    g = DiseaseGraph(course)
    pop = Population(DataFrame(id=1:n))
    initial = fill(:S,n)
    initial[high_entry ? (2:2:n) : (1:16:n)] .= :I
    function model(home_fraction)
        risk = SourceRates(RateFormula(:outside), RateFormula(:beta)*contacts(n,home_fraction))
        rates = course === :SIS ? (acquire=risk, recover=0.25) :
                (acquire=risk, progress=0.5, recover=0.25, wane=1/35)
        EpidemicModel(ILM, g, pop, initial, (0.0,Float64(days)), rates)
    end

    # Use the same outbreak and keep the same result for each visit
    # shared by the two schedules. Every seventh person has no visits.
    truth = (outside=outside, beta=0.25*contact_ratio)
    sim = simulate!(StableRNG(seed), Simulation(model(home),truth))
    times = [(i,Float64(t)) for i in 1:n for t in 3:3:days if i % 7 != 0]
    missed = rand(StableRNG(seed+1),length(times)) .< 0.1
    tests = VisitSchedule(times; sensitivity, specificity=0.99, missed)
    results = observe(StableRNG(seed+2), sim, tests)
    keep = [t % every == 0 for (i,t) in times]
    law = VisitSchedule(times[keep]; sensitivity=assumed_sensitivity,
                        specificity=0.99, missed=missed[keep])
    records = HistoryObservations(model(assumed_home), law, results.data[keep])
    (; records, truth, history=sim.history)
end

function initialize(records; seed=815401)
    fit = MCMC(records; parameters=(outside=0.008, beta=0.35),
               priors=(outside=Gamma(1.0,0.01), beta=Gamma(2.0,0.25)))
    rng = StableRNG(seed)
    for (outside,beta) in ((0.003,0.18), (0.009,0.34), (0.005,0.56), (0.024,0.9))
        start!(rng, fit; initializer=GuidedStart(proposals=2, refinement=1, disperse=false),
               parameters=(; outside,beta))
    end
    fit
end

function compare(records; seed=815404, warmup=100, sweeps=500)
    fit = initialize(records)
    q = (InferenceQuestion(:parameter,:beta), InferenceQuestion(:ever,7))
    pilot = tune_sampler(StableRNG(seed), fit, q...; warmup, sweeps,
                         strategies=(:forward,:conditional))
    (; fit,pilot)
end

# Six independently chosen paths per rate update for this panel.
function schedule(fit, strategy)
    q = (InferenceQuestion(:parameter,:beta), InferenceQuestion(:ever,7))
    plan = sampling_plan(fit, q...; strategy)
    @assert length(plan.moves) == 2
    path, rates = plan.moves
    @assert path isa Union{ConditionalPath,ResamplePath} && rates isa RateGibbs
    (ntuple(_ -> path, 6)..., rates)
end

# Warmup was unrecorded. Row one in each chain is its starting history.
function series(fit)
    chains = fit.markov_chains
    sweeps = first(chains).saved_sweeps
    all(c -> c.saved_sweeps == sweeps, chains) || error("Match saved sweeps across chains")
    array() = zeros(length(sweeps)-1, length(chains))
    x = (ever=array(), outside=array(), contact=array(), prevalence=array(), episodes=array())
    for (j,chain) in enumerate(chains), k in axes(x.ever,1)
        draw = chain.draws[k+1]
        h = draw.history
        people = eachindex(h.initial)
        x.ever[k,j] = any(e -> e.individual == 7, acquisitions(h))
        x.outside[k,j] = draw.parameters.outside
        x.contact[k,j] = draw.parameters.beta
        x.prevalence[k,j] = count(i -> state_at(h,i,last(h.window)) == :I, people)/length(people)
        x.episodes[k,j] = count(_ -> true, acquisitions(h))
    end
    x
end

function diagnostics(fit)
    rows = DataFrame()
    for (key,x) in pairs(series(fit))
        n = size(x,1)
        n >= 10 || error("Save at least ten draws per chain to calculate diagnostics")
        lag = min(2500, n ÷ 2 - 1)
        binary = key == :ever
        if maximum(x) - minimum(x) <= 5e-14 * max(1, abs(mean(x)))
            rhat = bulk = tail = se = NaN
        else
            d = Diagnostics.ess_rhat(x; kind=binary ? :bulk : :rank, maxlag=lag)
            rhat, bulk = d.rhat, d.ess
            tail = binary ? NaN : Diagnostics.ess(x; kind=:tail, maxlag=lag)
            se = Diagnostics.mcse(x; kind=mean, maxlag=lag)
        end
        passed = rhat <= 1.01 && bulk >= 400 && (binary || tail >= 400)
        push!(rows, (; quantity=key, estimate=mean(x), mcse=se, rhat, bulk, tail, passed); cols=:union)
    end
    rows
end

end
