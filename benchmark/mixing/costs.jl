# Aggregate measurements across serial chains. Missing counters stay missing.
isdefined(@__MODULE__, :run_info) || include("summarize.jl")

function run_costs(run)
    read_rows(stem) = reduce(vcat, [CSV.read(joinpath(run.folder, "$stem-$s.csv"), DataFrame)
                                    for s in run.seeds])
    times = read_rows("time")
    phase(name, col) = sum(times[times.phase .== name, col])
    has_risk = all(s -> isfile(joinpath(run.folder,"risk-$s.csv")), run.seeds)
    risk = has_risk ? read_rows("risk") : DataFrame()
    # Early exports omitted the row number. The first sweep is row one in these files.
    if !hasproperty(risk,:sweep)
        risk.sweep = repeat(1:run.settings["total"], length(run.seeds))
    end
    warm = risk.sweep .<= run.warmup
    retained = .!warm
    @assert count(retained) == (run.settings["total"]-run.warmup) * length(run.seeds)
    function stat(col, f=sum, keep=retained)
        hasproperty(risk, col) && any(keep) || return missing
        return f(risk[keep,col])
    end
    event_info = all(s -> isfile(joinpath(run.folder,"events-$s.csv")), run.seeds) ?
                 read_rows("events") : DataFrame()
    function event_count(col, reduce_values=sum)
        hasproperty(event_info,col) || return missing
        event_info.sweep == risk.sweep || error("Event counters and risk records differ")
        return reduce_values(event_info[retained,col])
    end
    network_info = all(s -> isfile(joinpath(run.folder,"network-$s.csv")), run.seeds) ?
                   read_rows("network") : DataFrame()
    function network_count(col)
        hasproperty(network_info,col) || return missing
        network_info.sweep == risk.sweep || error("Network counters and risk records differ")
        return sum(network_info[retained,col])
    end
    change = hasproperty(risk,:changes) ? :changes : :changed
    optional = isfile(joinpath(run.folder, "blocks-$(first(run.seeds)).csv"))
    blocks = optional ? read_rows("blocks") : nothing
    function block(col, name=nothing, f=sum)
        optional || return missing
        values = name === nothing ? blocks[!,col] : blocks[blocks.block .== name,col]
        isempty(values) || any(ismissing, values) ? missing : f(values)
    end
    seconds = run.sampling
    n = count(retained)
    risk_changes = stat(change)
    if ismissing(risk_changes) && optional
        name = "risk" in blocks.block ? "risk" : "joint_parameters"
        risk_changes = block(:changes, name)
    end
    return (; model=run.settings["model"], variant=run.name, revision=run.settings["revision"],
             chains=length(run.seeds), production_sweeps=n,
             probe_seconds=phase("compilation", :seconds), initialization=run.initialization,
             warmup=run.warmup_time, warmup_compile_seconds=phase("warmup", :compile_seconds),
             sampling=seconds,
             sampling_compile_seconds=phase("sampling", :compile_seconds),
             sampling_gc_seconds=phase("sampling", :gc_seconds),
             bytes_per_sweep=phase("sampling", :bytes)/n, ms_per_sweep=1000seconds/n,
             epidemic_replays=block(:likelihood_calls), sequence_calls=block(:sequence_calls),
             event_seconds=block(:seconds,"events"), event_draws=block(:draws,"events"),
             event_proposals=block(:proposals,"events"), event_accepted=block(:accepted,"events"),
             event_support_failures=block(:support_failures,"events"),
             infection_proposals=event_count(:infection_proposals),
             infection_accepted=event_count(:infection_accepted),
             reversal_proposals=event_count(:reversal_proposals),
             reversal_support_failures=event_count(:reversal_support_failures),
             reversal_accepted=event_count(:reversal_accepted),
             reversals_kept=event_count(:reversals_kept),
             swap_accepted=event_count(:swap_accepted),
             guide_attempts=event_count(:guide_attempts),
             guide_skipped=event_count(:guide_skipped),
             guide_scores=event_count(:guide_scores),
             guide_incumbent=event_count(:guide_incumbent),
             guide_changed=event_count(:guide_changed),
             guide_sources=event_count(:guide_sources),
             guide_checks=event_count(:guide_checks),
             guide_accepted=event_count(:guide_accepted),
             max_guide_error=event_count(:max_guide_error,maximum),
             mean_event_change=block(:mean_event_change_fraction,"events",mean),
             no_event_change=block(:no_event_change_fraction,"events",mean),
             changed_parents=block(:changed_parents,"network"),
             network_proposals=block(:proposals,"network"),
             network_draws=block(:draws,"network"), network_accepted=block(:accepted,"network"),
             exchange_attempts=network_count(:exchange_attempts),
             exchange_proposals=network_count(:exchange_proposals),
             exchange_accepted=network_count(:exchange_accepted),
             exchange_reassignments=network_count(:exchange_reassignments),
             risk_changes_first100=stat(change,sum,risk.sweep .<= 100), risk_changes,
             target_calls=stat(:target_calls), slice_expansions=stat(:slice_expansions),
             gradient_calls=stat(:gradient_calls), divergences=stat(:divergence),
             warmup_divergences=stat(:divergence,sum,warm),
             mean_depth=stat(:tree_depth,mean), max_depth=stat(:tree_depth,maximum),
             min_step=stat(:step_size,minimum), max_step=stat(:step_size,maximum),
             min_inverse_mass=stat(:min_inverse_mass,minimum),
             max_inverse_mass=stat(:max_inverse_mass,maximum),
             mean_leapfrog_steps=stat(:n_steps,mean))
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 2 || error("Expected OUTPUT.csv RUN_DIRECTORY...")
    CSV.write(ARGS[1], DataFrame(run_costs.(run_info.(ARGS[2:end]))))
end
