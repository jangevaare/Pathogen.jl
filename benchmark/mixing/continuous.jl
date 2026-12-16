# Four kernels on the same fixed or changing SIR conditional.
isdefined(@__MODULE__, :run_suite) || include("run.jl")
isdefined(@__MODULE__, :ConditionalNUTS) || include("nuts.jl")
include("conditional_reference.jl")
import AbstractMCMC, SliceSampling

const RISK_METHODS = ("raw", "transformed", "slice", "nuts")
function risk_method(name)
    name == "raw" && return AdaptiveMH()
    name == "transformed" && return TransformedMH()
    name == "slice" && return SliceUpdate()
    name == "nuts" && return ConditionalNUTS()
    name == "nuts_diag" && return ConditionalNUTS(diagonal=true)
    name == "nuts_diag90" && return ConditionalNUTS(diagonal=true, target_acceptance=0.9)
    error("Unknown risk update $name")
end

function measured_step(rng, update, target, x, state; kwargs...)
    score = target.logdensity
    before = score.calls
    step = parameter_step(rng, update, target, x, state; kwargs...)
    # Each analytic gradient evaluation also returns the density. The
    # additional ordinary scores include a fresh starting score when used.
    ngrad = get(step.info, :gradient_calls, 0)
    calls = score.calls - before + ngrad
    info = merge(step.info, (; target_calls=calls, changed=x != step.parameters))
    return merge(step, (; info))
end

# This restricted adapter rebuilds the smooth target after *every* history
# and network update. The core accepts the result through its usual risk
# scorer, replaying accepted candidates to populate the generic rate cache.
struct SIRRiskUpdate{K} <: AbstractParameterUpdate
    method::K
end
# The first diagonal mass update occurs later than sweep 100. Exercise
# that code on the disposable fit regardless of the target acceptance.
preflight_sweeps(update::SIRRiskUpdate) = preflight_sweeps(update.method)
preflight_sweeps(update::ConditionalNUTS) = update.diagonal ? 200 : 100
Pathogen._initial_covariance(update::SIRRiskUpdate, priors) =
    Pathogen._initial_covariance(update.method, priors)
Pathogen._adaptation_values(update::SIRRiskUpdate, priors, x) =
    Pathogen._adaptation_values(update.method, priors, x)
function Pathogen.parameter_step(rng::AbstractRNG, update::SIRRiskUpdate, target::ParameterTarget,
                                 x, state; kwargs...)
    t = target.logdensity
    density = SIRRiskDensity(t.work.model, t.current.events, t.current.network;
                             condition_on_network=t.conditioned)
    conditional = ParameterTarget(SIRScore(density), target.priors)
    return measured_step(rng, update.method, conditional, x, state; kwargs...)
end

function full_risk_suite(output, total, attempts; events, methods=RISK_METHODS,
                         seeds=SIR_CHAIN_SEEDS, initializer=sir_start)
    configure(f, name) = EpidemicSampler(risk_parameters=name == "ordinary" ? AdaptiveMH() : SIRRiskUpdate(risk_method(name)),
                                        transmission_network=ConditionalNetworkDraw(true),
                                        event_times=events)
    return run_suite(output, :tn, total, attempts, methods; seeds, configure, initializer)
end

# These starts are deliberately separated on all three natural coordinates.
const CONDITIONAL_STARTS = ([1e-5, 3.10, 0.080], [5e-4, 4.70, 0.120],
                            [1e-4, 3.55, 0.150], [2e-4, 4.25, 0.055])

function fixed_target(f)
    sim = f.simulation
    density = SIRRiskDensity(f.mcmc, sim.events, sim.transmission_network;
                             condition_on_network=true)
    return ParameterTarget(SIRScore(density), f.mcmc.risk_priors)
end

function fixed_state(f, method, i, seed=SIR_CHAIN_SEEDS[i])
    t = fixed_target(f)
    x = copy(CONDITIONAL_STARTS[i])
    isfinite(t(x)) || error("Invalid fixed starting point")
    initial = Pathogen._initial_covariance(method, t.priors)
    rng = seed == f.data_seed ? copy(f.data_rng) : MersenneTwister(seed)
    return (; rng, t, initial, moments=Pathogen.OnlineStats.CovMatrix(),
             x, proposal=initial, sampler_state=nothing)
end

function fixed_phase!(method, work, warmup, steps, chunk, draws, info, times)
    (; rng, t, initial, moments, x, proposal, sampler_state) = work
    for lo in first(steps):chunk:last(steps)
        hi = min(lo + chunk - 1, last(steps))
        start = time_ns()
        for i in lo:hi
            move = measured_step(rng, method, t, x, sampler_state; covariance=proposal,
                                 iteration=i, adapt_until=warmup)
            x, sampler_state = move.parameters, move.state
            draws[i,:] .= x
            info[i] = merge(move.info, (; sweep=i, warmup=i<=warmup))
            if initial !== nothing && i <= warmup
                Pathogen.OnlineStats.fit!(moments, Pathogen._adaptation_values(method, t.priors, x))
                if i % 100 == 0 || i == warmup
                    proposal = Pathogen._adapted_covariance(moments, initial, proposal, 1e-6)
                end
            end
        end
        push!(times, (sweep=hi, seconds=(time_ns()-start) * 1e-9))
    end
    return merge(work, (; x, proposal, sampler_state))
end

function fixed_chain(f, method, index, total, warmup, chunk, seed=SIR_CHAIN_SEEDS[index])
    draws = Matrix{Float64}(undef, total, 3)
    info = Vector{NamedTuple}(undef, total)
    times = NamedTuple[]
    start = @timed fixed_state(f, method, index, seed)
    init = @timed fixed_phase!(method, start.value, warmup, 1:warmup, chunk, draws, info, times)
    run = @timed fixed_phase!(method, init.value, warmup, warmup+1:total, chunk, draws, info, times)
    @assert all(isfinite, draws)
    return (; draws, info, times, start=_sir_timing(start), init=_sir_timing(init),
             run=_sir_timing(run))
end

function fixed_suite(output, total; warmup=total÷5, chunk=max(1,min(100,total÷100)),
                     methods=RISK_METHODS, quadrature=(128,256), seeds=SIR_CHAIN_SEEDS)
    0 < warmup < total || throw(ArgumentError("Expected 0 < warmup < total"))
    length(seeds) == length(CONDITIONAL_STARTS) && allunique(seeds) ||
        throw(ArgumentError("Provide a distinct seed for each fixed starting point"))
    BLAS.set_num_threads(1)
    f = sir_fixture(:tn)
    meta = metadata()
    names = Pathogen._parameters(f.simulation.risk_parameters)
    mkpath(output)
    for n in quadrature
        reference = DataFrame(conditional_reference(f, n))
        insertcols!(reference, 1, :quantity => names)
        CSV.write(joinpath(output, "reference-$n.csv"), reference)
    end
    for name in methods
        folder, method = joinpath(output, name), risk_method(name)
        settings = (; meta..., model="fixed_tn", data_seed=f.data_seed, total, warmup,
                     seeds=collect(seeds), attempts=0, chunk, sampler=repr(method),
                     adapt_cov=100, regularization=1e-6)
        record_run(folder, settings) do
            probe = preflight_sweeps(method)
            preflight = @timed fixed_chain(f, method, 1, 2probe, probe, chunk)
            report(folder, "compilation preflight $(preflight.time) s")
            for (i, seed) in enumerate(seeds)
                initial = fixed_state(f, method, i, seed)
                signature = initial_fingerprint(f.mcmc, f.simulation.events,
                    f.simulation.transmission_network, initial.x, nothing, initial.rng)
                write(joinpath(folder, "start-$seed.sha256"), signature)
                GC.gc()
                fit = fixed_chain(f, method, i, total, warmup, chunk, seed)
                rows = [(; seed, phase, t...) for (phase,t) in (("initialization",fit.start),
                         ("warmup",fit.init), ("sampling",fit.run))]
                i == 1 && pushfirst!(rows, (; seed, phase="compilation", _sir_timing(preflight)...))
                CSV.write(joinpath(folder, "time-$seed.csv"), rows)
                CSV.write(joinpath(folder, "chunks-$seed.csv"), fit.times)
                CSV.write(joinpath(folder, "risk-$seed.csv"), fit.info)
                CSV.write(joinpath(folder, "initial-$seed.csv"),
                          DataFrame(quantity=names, value=CONDITIONAL_STARTS[i]))
                save_draws(folder, seed, (; names, roles=fill(:sampled, 3), sweeps=[1:total],
                                          values=[fit.draws]))
                report(folder, "$seed saved  sampling $(fit.run.seconds) s  peak $(Sys.maxrss()) bytes")
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    args = filter(!=("--diagonal"), ARGS)
    length(args) in (2,4) || error("Expected OUTPUT TOTAL_SWEEPS [WARMUP FIRST_SEED] [--diagonal]")
    total = parse(Int, args[2])
    warmup = length(args) == 4 ? parse(Int,args[3]) : total÷5
    start = length(args) == 4 ? parse(Int,args[4]) : first(SIR_CHAIN_SEEDS)
    methods = "--diagonal" in ARGS ? ("nuts_diag", reverse(RISK_METHODS)...) : RISK_METHODS
    fixed_suite(args[1], total; warmup, seeds=start:start+3, methods)
end
