# julia --project=benchmark/mixing benchmark/mixing/run.jl OUTPUT tn 5000 5000 b5 b20 shift
using CSV, Dates, LinearAlgebra, Pkg, Statistics, TOML, Serialization, SHA
using Pathogen
include("timing.jl")

function configuration(fixture, name)
    tn = fixture.model == :tn
    exchange = match(r"^(.+)_exchange([0-9]+)$", name)
    exchanges = 0
    if exchange !== nothing
        tn && error("Only PhyloILM uses parent exchanges")
        name = exchange.captures[1]
        exchanges = parse(Int, exchange.captures[2])
    end
    extra = match(r"^(.+)_parents([0-9]+)$", name)
    proposals = 1
    if extra !== nothing
        tn && error("Only PhyloILM uses single-parent proposals")
        name = extra.captures[1]
        proposals = parse(Int,extra.captures[2])
    end
    network = tn ? ConditionalNetworkDraw(name != "marginal") : ParentMove(; proposals, exchanges)
    flip = match(r"^(.+)_rev([0-9]+)$", name)
    reversals = 0
    if flip !== nothing
        name = flip.captures[1]
        reversals = parse(Int, flip.captures[2])
    end
    if tn && startswith(name, "swap")
        threshold = parse(Float64, name[5:end])
        events = SIRTimeGibbs(; link_rate=1.0, swap_rate=threshold, reversals)
        return EpidemicSampler(; event_times=events, transmission_network=network)
    end
    if startswith(name, "window")
        # For example, window0.5 uses five sequence batches, window0.5x10 uses ten.
        parts = split(name[7:end], 'x')
        length(parts) in (1,2) || error("Expected windowWIDTH or windowWIDTHxBATCHES")
        width = parse(Float64, first(parts))
        batches = length(parts) == 2 ? parse(Int, last(parts)) : 5
        events = SIRTimeGibbs(; link_rate=1.0, infection_window=width, sequence_batches=batches, reversals)
        return EpidemicSampler(; event_times=events, transmission_network=network)
    end
    if (tn && name in ("gibbs", "linked", "linked_shift", "group0.1", "group10")) ||
       (!tn && name in ("gibbs5", "linked5", "linked10", "linked20"))
        rate = if startswith(name, "gibbs")
            Inf
        elseif startswith(name, "group")
            parse(Float64, name[6:end])
        else
            1.0
        end
        sequence_batches = tn ? 5 : parse(Int, match(r"\d+$", name).match)
        events = SIRTimeGibbs(; link_rate=rate, sequence_batches, shift=name == "linked_shift", reversals)
        return EpidemicSampler(; event_times=events, transmission_network=network)
    end
    flip === nothing || error("Reversals require SIRTimeGibbs")
    batches = name in ("b5", "scale") ? 5 : 20
    σ = name == "scale" ? (tn ? 0.25 : 0.15) : 1.0
    name in ("b5", "b20", "scale") || (tn && name in ("shift", "marginal")) ||
        (!tn && name == "split") || error("Unknown configuration $name for $(fixture.model)")
    events = BatchedEventMoves(σ; batches, shift=name == "shift")
    return EpidemicSampler(; event_times=events, transmission_network=network,
                           joint_parameters=!tn && name != "split")
end

# Choose summaries from the fixed data before looking at any fitted chains.
function quantities(f, m)
    dates = f.mcmc.event_observations.infection
    cases = sort(findall(isfinite, dates); by=i -> dates[i])
    early, middle, late = first(cases), cases[cld(length(cases), 2)], last(cases)
    parents = [(0, early)]
    for id in (early, middle, late)
        parent = Pathogen._source(id, f.simulation.transmission_network)
        if parent !== nothing && !isnan(dates[parent])
            push!(parents, (parent, id))
        end
    end
    prior_only = f.model == :phylo ? (first(Pathogen._parameters(
        only(m.markov_chains).risk_parameters[1])),) : ()
    t = dates[middle]
    custom = (early_to_middle=d -> d.events.infection[middle] - d.events.infection[early],
              infectious_at_median_report=d -> count(i -> d.events.infection[i] <= t &&
                  (isnan(d.events.removal[i]) || t < d.events.removal[i]), eachindex(dates)))
    return (; event_ids=(early, middle, late), parents, graph=true, custom, prior_only)
end

function save_draws(folder, seed, draws)
    CSV.write(joinpath(folder, "schema.csv"), DataFrame(quantity=draws.names, role=draws.roles))
    data = DataFrame(only(draws.values), Symbol.(draws.names))
    insertcols!(data, 1, :sweep => only(draws.sweeps))
    CSV.write(joinpath(folder, "draws-$seed.csv"), data)
end

# Keep the original population IDs so the follow-up check can find people
# who mix poorly outside the three prespecified example summaries. These
# compact arrays are for the synthetic SIR fixtures only.
function save_history(folder, seed, mc, warmup)
    first_sweep = warmup + 1
    n = length(mc.events[1].infection)
    infection = Matrix{Float64}(undef, length(mc) - warmup, n)
    removal = similar(infection)
    source = similar(infection, Int32)
    for (row, sweep) in enumerate(first_sweep:length(mc))
        events = mc.events[sweep + 1]
        network = mc.transmission_network[sweep + 1]
        for id in 1:n
            infection[row,id] = events.infection[id]
            removal[row,id] = events.removal[id]
            source[row,id] = Pathogen._diagnostic_parent(network, id)
        end
    end
    serialize(joinpath(folder, "history-$seed.jls"), (; seed, first_sweep, infection, removal, source))
end

# Time fixed-size chunks so an equal-budget comparison can stop at an
# observed wall-time boundary. No serialization occurs inside the clock.
function run_chunks!(rng, m, n, sampler, warmup, chunk, times, tuning)
    for lo in 1:chunk:n
        count = min(chunk, n - lo + 1)
        start = time_ns()
        iterate!(rng, m, count, sampler; adapt_until=warmup, progress=false, tuning...)
        push!(times, (sweep=length(only(m.markov_chains)), seconds=(time_ns() - start) * 1e-9))
    end
end

function report(folder, message)
    open(joinpath(folder, "progress.log"), "a") do io
        println(io, now(UTC), " UTC  ", message)
    end
end

# Hash the arrays and stream without copying them into a report. Comparing
# a few scalar starting values alone cannot establish paired histories.
function initial_fingerprint(m, e, network, risk, substitution, rng)
    buf = IOBuffer()
    obs = m.event_observations
    # Equal BitVectors can have different serialized storage. Compare the
    # logical flags and bases across separately initialized experiments.
    sequences = obs.seq === nothing ? nothing :
                [s === nothing ? nothing : String(s) for s in obs.seq]
    for x in (m.starting_states, Matrix(m.population.risks), m.population.distances,
              obs.infection, obs.removal, sequences, m.event_extents,
              [repr(m.risk_priors[i]) for i in 1:length(m.risk_priors)],
              m.substitution_model_prior, m.transmission_network_prior,
              e.infection, e.removal, e.exposure, Vector{Bool}(network.external), network.internal,
              risk, substitution, rand(copy(rng), UInt64, 16))
        serialize(buf, x)
    end
    return bytes2hex(sha256(take!(buf)))
end

function initial_fingerprint(p)
    d = Pathogen._diagnostic_saved_draw(only(p.mcmc.markov_chains), 0, 1)
    return initial_fingerprint(p.mcmc, d.events, d.network,
        convert(Vector{Float64}, d.risk_parameters), d.substitution_model, p.rng)
end

function timed_chain(folder, fixture, p, sampler, total, warmup, chunk, preflight;
                     tuning=NamedTuple(), opts=quantities(fixture, p.mcmc))
    times = NamedTuple[]
    # Compile the final adaptation boundary and at least one frozen step
    # on the disposable probe, including when the real warmup is long.
    cutoff = Ref(preflight == 0 ? warmup : min(preflight, warmup))
    runner = (rng, m, n) -> run_chunks!(rng, m, n, sampler, cutoff[], chunk, times, tuning)
    phase_rows = NamedTuple[]
    function mark(phase, timing)
        push!(phase_rows, (; seed=p.seed, phase, timing...))
        if phase == :compilation
            empty!(times)
            cutoff[] = warmup
        end
        report(folder, "$(p.seed) $phase  $(timing.seconds) s")
    end
    write(joinpath(folder, "start-$(p.seed).sha256"), initial_fingerprint(p))
    GC.gc()
    fit = timed_sir(runner, fixture, p.seed; sweeps=total-warmup, warmup, initialized=p,
                    compile_sweeps=preflight, on_phase=mark)
    m = fit.mcmc
    mc = only(m.markov_chains)
    @assert length(mc) == total && all(isfinite, mc.log_posterior)
    @assert first(times).sweep == min(chunk, warmup) && last(times).sweep == total
    CSV.write(joinpath(folder, "chunks-$(p.seed).csv"), times)
    CSV.write(joinpath(folder, "time-$(p.seed).csv"), phase_rows)
    blocks = sampler_statistics(m; burnin=warmup)
    CSV.write(joinpath(folder, "blocks-$(p.seed).csv"), blocks)
    info = [merge(s.risk.info, (; sweep=s.iteration, warmup=s.iteration<=warmup,
             changes=s.risk.changes, proposals=s.risk.proposals,
             accepted=s.risk.accepted, support_failures=s.risk.support_failures)) for s in mc.statistics]
    CSV.write(joinpath(folder, "risk-$(p.seed).csv"), info)
    if !isempty(first(mc.statistics).events.info)
        events = [merge(s.events.info, (; sweep=s.iteration, warmup=s.iteration<=warmup)) for s in mc.statistics]
        CSV.write(joinpath(folder, "events-$(p.seed).csv"), events)
    end
    if !isempty(first(mc.statistics).network.info)
        network = [merge(s.network.info, (; sweep=s.iteration, warmup=s.iteration<=warmup)) for s in mc.statistics]
        CSV.write(joinpath(folder, "network-$(p.seed).csv"), network)
    end
    initial = diagnostic_values(Pathogen._diagnostic_saved_draw(mc, 0, 1); opts...)
    CSV.write(joinpath(folder, "initial-$(p.seed).csv"),
              DataFrame(quantity=initial.names, value=initial.values))
    save_draws(folder, p.seed, diagnostic_draws(m; opts...))
    if fixture.model in (:tn, :phylo, :phylo_ascertained)
        save_history(folder, p.seed, mc, warmup)
    end
    report(folder, "$(p.seed) saved  process peak $(Sys.maxrss()) bytes")
    return nothing
end

function metadata()
    root = realpath(joinpath(@__DIR__, "..", ".."))
    realpath(pkgdir(Pathogen)) == root || error("Expected $root, loaded $(pathof(Pathogen))")
    revision = readchomp(`git -C $root rev-parse HEAD`)
    tracked = readchomp(`git -C $root status --porcelain -- src ext benchmark/mixing Project.toml`)
    versions = Dict(p.name => string(p.version) for p in values(Pkg.dependencies())
                    if p.version !== nothing)
    sources = Dict{String, String}()
    for p in values(Pkg.dependencies())
        if p.is_tracking_path && ispath(joinpath(p.source, ".git"))
            sources[p.name] = readchomp(`git -C $(p.source) rev-parse HEAD`)
        end
    end
    return (; revision, tracked_changes=tracked, sources, path=pathof(Pathogen), julia=string(VERSION),
             threads=Threads.nthreads(), blas_threads=BLAS.get_num_threads(), processes=1,
             cpu=Sys.CPU_NAME, versions)
end

function record_run(work, folder, settings)
    ispath(folder) && error("Use a new output directory or remove the old run at $folder")
    mkpath(folder)
    open(joinpath(folder, "settings.toml"), "w") do io
        TOML.print(io, Dict(string(k) => v for (k, v) in pairs(settings)); sorted=true)
    end
    status = joinpath(folder, "status.txt")
    write(status, "running\n")
    report(folder, "started")
    try
        work()
        report(folder, "completed")
        write(status, "complete\n")
    catch e
        open(joinpath(folder, "error.log"), "w") do io
            showerror(io, e, catch_backtrace())
        end
        write(status, "failed\n")
        report(folder, "failed")
        rethrow()
    end
end

preflight_sweeps(::AbstractParameterUpdate) = 100

function run_suite(output, model, total, attempts, variants;
                   seeds=SIR_CHAIN_SEEDS, warmup=total÷5, chunk=max(1, min(100, total÷50)),
                   configure=configuration, initializer=sir_start)
    0 < warmup < total || throw(ArgumentError("Expected 0 < warmup < total"))
    chunk > 0 || throw(ArgumentError("Need a positive chunk size"))
    isempty(variants) && throw(ArgumentError("Select at least one sampler"))
    BLAS.set_num_threads(1)
    meta = metadata()
    fixture = sir_fixture(model)
    samplers = [configure(fixture, name) for name in variants]
    mkpath(output)
    # Compile initialization before measuring the four starts.
    init_probe = @timed initializer(fixture, first(seeds); attempts=min(attempts, 100))
    report(output, "initialization preflight $(init_probe.time) s")
    prepared = [timed_sir_start(fixture, seed; attempts, initializer) for seed in seeds]
    for (name, sampler) in zip(variants, samplers)
        folder = joinpath(output, name)
        settings = (; meta..., model=string(model), data_seed=fixture.data_seed,
                     data_attempts=fixture.data_attempts, seeds=collect(seeds), attempts, total,
                     warmup, chunk, initializer=string(initializer),
                     sampler=repr(sampler), adapt_cov=100, regularization=1e-6,
                     init_probe_seconds=init_probe.time)
        record_run(folder, settings) do
            for (i, p) in enumerate(prepared)
                # Exercise a diagonal metric update as well as the frozen
                # step on the disposable chain in the longer NUTS runs.
                probe = preflight_sweeps(sampler.risk_parameters)
                preflight = i == 1 ? min(warmup, probe) : 0
                timed_chain(folder, fixture, p, sampler, total, warmup, chunk, preflight)
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 5 || error("Expected OUTPUT MODEL TOTAL_SWEEPS ATTEMPTS SAMPLER...")
    run_suite(ARGS[1], Symbol(ARGS[2]), parse(Int, ARGS[3]), parse(Int, ARGS[4]), ARGS[5:end])
end
