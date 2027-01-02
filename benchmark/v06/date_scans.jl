# Run with julia --project=docs benchmark/v06/date_scans.jl
#
# This controlled comparison holds rates fixed to isolate the cost and
# coverage of date proposals. The teaching studies compare complete
# schedules and estimate the parameters.
using Pathogen, Random, Statistics, DataFrames, CSV
include("../../docs/examples/hagelloch/hagelloch_ilm.jl")
include("../../docs/examples/tomato/inspections.jl")

function compare_dates(study, problem, seed)
    fit = MCMC(problem)
    start!(MersenneTwister(seed),fit; parameters=problem.parameters)
    initial = only(fit.markov_chains).current
    groups = Pathogen._date_groups(problem,initial.history)
    n = length(groups)
    width = (last(problem.model.window)-first(problem.model.window))/20
    attempts = lcm(n,ceil(Int,sqrt(n)))
    counts = Dict(:single=>1, :batch=>ceil(Int,sqrt(n)), :pass=>n)
    rows = NamedTuple[]
    for scan in shuffle(MersenneTwister(seed+1),[:single,:batch,:pass])
        schedule = Schedule(ShiftEventTime(width;scan))
        sweeps = div(attempts,counts[scan])
        # Prepare the same code path on an independent, disposable chain.
        run!(target,sweeps) = iterate!(MersenneTwister(seed+counts[scan]),target,sweeps,
                                      schedule;save_every=0)
        run!(deepcopy(fit),1)
        target = deepcopy(fit)
        elapsed = @timed run!(target,sweeps)
        chain = only(target.markov_chains)
        stats = only(values(chain.stats))
        @assert stats.attempts == attempts
        @assert logtarget(problem,chain.current.state) ≈ sum(chain.current.components)
        after = Dict(e.id=>e.time for e in chain.current.history)
        displacement = mean(abs(after[e.id]-e.time) for e in groups)
        push!(rows,(;study,people=length(problem.model.initial),seed,scan,groups=n,
                     per_sweep=counts[scan],sweeps,attempts,changed=stats.changed,
                     untouched=n-length(stats.attempted_dates),mean_days_moved=displacement,
                     seconds=elapsed.time,bytes=elapsed.bytes,compile_seconds=elapsed.compile_time))
    end
    @assert only(r.untouched for r in rows if r.scan === :pass) == 0
    return rows
end

function date_experiment()
    rows = NamedTuple[]
    for full in (false,true)
        for (name,problem) in ((:tomato,inspections_problem(;full)),
                               (:hagelloch,hagelloch_problem(;family=ILM,full)))
            for seed in (2201,2202)
                append!(rows,compare_dates(name,problem,seed))
            end
        end
    end
    return sort(DataFrame(rows),[:study,:people,:seed,:per_sweep])
end

if abspath(PROGRAM_FILE) == @__FILE__
    println(stderr,(julia=VERSION,pathogen=pkgversion(Pathogen),csv=pkgversion(CSV),
            dataframes=pkgversion(DataFrames),threads=Threads.nthreads(),cpu=Sys.CPU_NAME))
    CSV.write(stdout,date_experiment())
end
