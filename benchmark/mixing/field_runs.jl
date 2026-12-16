isdefined(@__MODULE__, :run_suite) || include("run.jl")
isdefined(@__MODULE__, :field_fixture) || include("field.jl")

function field_quantities(f)
    dates = f.mcmc.event_observations.infection
    cases = sort(findall(isfinite, dates); by=i -> dates[i])
    ids = first(cases), cases[cld(length(cases),2)], last(cases)
    custom = if f.d0 === nothing
        NamedTuple()
    else
        (log_intensity_at_d0=d -> log(d.risk_parameters[2]) - d.risk_parameters[3]*log(f.d0),)
    end
    return (; event_ids=ids, parents=[(0,id) for id in ids], graph=true, custom)
end

function field_suite(output, model, total, attempts, names;
                     warmup=total÷2, chunk=max(1, min(100,total÷50)), nchains=4)
    BLAS.set_num_threads(1)
    meta = metadata()
    f = merge(field_fixture(model), (data_seed=0,))
    seeds = collect(f.seeds[1:nchains])
    opts = field_quantities(f)
    mkpath(output)
    probe = @timed field_start(f, first(seeds); attempts=min(attempts, 100))
    prepared = map(seeds) do seed
        init = @timed field_start(f, seed; attempts)
        (; init.value..., data_seed=f.data_seed, initialization=_sir_timing(init))
    end
    for name in names
        choice = name in ("pilot_fixed", "pilot_ridge") ? :pilot : Symbol(name)
        sampler = field_sampler(f, choice)
        tuning = (adapt_cov=name == "pilot_fixed" ? 0 : 100,
                  regularization=name == "pilot_ridge" ? 0.05 : 1e-6)
        settings = (; meta..., model=string(model), seeds, attempts, total, warmup,
                     chunk, sampler=repr(sampler), tuning..., init_probe_seconds=probe.time)
        folder = joinpath(output, name)
        record_run(folder, settings) do
            for (i, p) in enumerate(prepared)
                preflight = i == 1 ? min(warmup, 100) : 0
                timed_chain(folder, f, p, sampler, total, warmup, chunk, preflight; tuning, opts)
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 5 || error("Expected OUTPUT MODEL TOTAL_SWEEPS ATTEMPTS SAMPLER...")
    field_suite(ARGS[1], Symbol(ARGS[2]), parse(Int, ARGS[3]), parse(Int, ARGS[4]), ARGS[5:end])
end
