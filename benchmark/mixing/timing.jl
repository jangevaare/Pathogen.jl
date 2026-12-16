isdefined(@__MODULE__, :sir_fixture) || include("fixtures.jl")

function _sir_timing(result)
    return (seconds=result[2],
            bytes=result[3],
            gc_seconds=result[4],
            compile_seconds=hasproperty(result, :compile_time) ? result.compile_time : missing)
end

"""
    timed_sir_start(fixture, seed=fixture.data_seed; attempts=5_000, initializer=sir_start)

Measure initialization and save the initialized chain and RNG for paired
timing runs. Reuse this result through `timed_sir(...; initialized=...)`.
"""
function timed_sir_start(fixture, seed::Integer=fixture.data_seed; attempts::Integer=5_000,
                         initializer=sir_start)
    timed = @timed initializer(fixture, seed; attempts=attempts)
    state = timed[1]
    return (; state..., attempts, model=fixture.model, data_seed=fixture.data_seed,
             initialization=_sir_timing(timed))
end

function _timed_sir_phase(run, state, sweeps)
    before = length(state.mcmc.markov_chains[1])
    timed = @timed run(state.rng, state.mcmc, sweeps)
    after = length(state.mcmc.markov_chains[1])
    after - before == sweeps ||
        error("The sampler appended $(after - before) sweeps, expected $sweeps")
    return _sir_timing(timed)
end

function _sir_compile(run, warmup_run, state, warmup, compile_sweeps)
    if warmup > 0
        warmup_run(state.rng, state.mcmc, min(warmup, compile_sweeps))
    end
    run(state.rng, state.mcmc, compile_sweeps)
    return nothing
end

"""
    timed_sir(run, fixture, seed=fixture.data_seed; sweeps, warmup=0, attempts=5_000,
              warmup_run=run, initialized=nothing, compile_sweeps=0,
              on_phase=(phase, timing)->nothing)

Time one chain on one process. Both runners take `(rng, mcmc, n)` and append
`n` sweeps to the sole chain in place. Warmup and sampling use the same RNG.
Use `warmup=0` and pass the total sweep count for an uninterrupted historical
run. Apply its diagnostic warmup cutoff afterward.

Pass a result of `timed_sir_start` as `initialized` to run multiple variants
from the same chain and RNG. The returned initialization timing then records
the shared cost. If `compile_sweeps > 0`, first invoke the runners on a disposable
copy of the chain and RNG. Use a runner with no external side effects for this
preflight.

The `timing` result gives wall seconds, bytes allocated, garbage collection
seconds and recorded Julia compilation seconds where available. It has
`compilation`, `initialization`, `warmup`, and `sampling` phases. Skipped phases
are `nothing`. The sampling wall time is the denominator for retained-draw
ESS rates. Data generation, state copies and phase callbacks are outside the
timed sampler calls.
"""
function timed_sir(run, fixture, seed::Integer=fixture.data_seed;
                   sweeps::Integer, warmup::Integer=0, attempts::Integer=5_000,
                   warmup_run=run, initialized=nothing, compile_sweeps::Integer=0,
                   on_phase=(phase, timing)->nothing)
    sweeps > 0 || throw(ArgumentError("Sampling sweeps must be positive"))
    warmup >= 0 || throw(ArgumentError("Warmup sweeps must be nonnegative"))
    compile_sweeps >= 0 || throw(ArgumentError("Compilation sweeps must be nonnegative"))
    prepared = initialized === nothing ? timed_sir_start(fixture, seed; attempts=attempts) : initialized
    (prepared.model, prepared.data_seed, prepared.seed) == (fixture.model, fixture.data_seed, seed) ||
        throw(ArgumentError("The initialized chain does not match the fixture and seed"))
    length(prepared.mcmc.markov_chains) == 1 ||
        throw(ArgumentError("Expected one initialized chain"))
    length(prepared.mcmc.markov_chains[1]) == 0 ||
        throw(ArgumentError("The initialized chain already contains completed sweeps"))

    on_phase(:initialization, prepared.initialization)
    compilation = nothing
    if compile_sweeps > 0
        disposable = (mcmc=deepcopy(prepared.mcmc), rng=copy(prepared.rng))
        timed = @timed _sir_compile(run, warmup_run, disposable, Int(warmup), Int(compile_sweeps))
        compilation = _sir_timing(timed)
        on_phase(:compilation, compilation)
    end

    state = (mcmc=deepcopy(prepared.mcmc), rng=copy(prepared.rng))
    warmup_time = nothing
    if warmup > 0
        warmup_time = _timed_sir_phase(warmup_run, state, Int(warmup))
        on_phase(:warmup, warmup_time)
    end
    sampling = _timed_sir_phase(run, state, Int(sweeps))
    on_phase(:sampling, sampling)
    timing = (; compilation, initialization=prepared.initialization, warmup=warmup_time, sampling)
    return (; state..., seed, attempts=prepared.attempts, warmup, sweeps, timing)
end
