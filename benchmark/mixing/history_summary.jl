# julia --project=benchmark/mixing benchmark/mixing/history_summary.jl OUTPUT_DIRECTORY RUN_DIR...
using CSV, Serialization
using DataFrames: DataFrame, groupby, insertcols!
using Statistics: median, quantile
import FFTW, MCMCDiagnosticTools, Pathogen

isdefined(@__MODULE__, :run_info) || include("summarize.jl")

const HISTORY_EVENT_TYPES = (:infection_time, :centered_infection_time, :removal_time,
                             :infectious_duration)

# Read only history files from trusted local benchmark runs. Serialization
# preserves the distinction between an initial case and an absent date.
function read_histories(run)
    first_sweep = run.warmup + 1
    draws = run.settings["total"] - run.warmup
    isempty(run.seeds) && error("No chains in $(run.folder)")
    histories = map(run.seeds) do seed
        path = joinpath(run.folder, "history-$seed.jls")
        isfile(path) || error("Missing retained history at $path")
        history = deserialize(path)
        history.seed == seed && history.first_sweep == first_sweep ||
            error("Seed or first retained sweep does not match run metadata in $path")
        shape = size(history.infection)
        size(history.removal) == size(history.source) == shape &&
            shape[1] == draws && draws > 0 && shape[2] > 0 ||
            error("History dimensions do not match retained sweeps in $path")
        return history
    end
    n = size(first(histories).infection, 2)
    all(h -> size(h.infection, 2) == n, histories) ||
        error("Population size differs across chains in $(run.folder)")
    return histories
end

function history_event_values(history, kind)
    infection, removal = history.infection, history.removal
    kind === :infection_time && return infection
    kind === :removal_time && return removal
    values = similar(infection)
    if kind === :centered_infection_time
        totals = zeros(size(infection, 1))
        counts = zeros(Int, length(totals))
        for id in axes(infection, 2), row in axes(infection, 1)
            date = infection[row, id]
            if isfinite(date)
                totals[row] += date
                counts[row] += 1
            end
        end
        # A draw with no finite times has a NaN mean.
        means = totals ./ counts
        for id in axes(infection, 2), row in axes(infection, 1)
            date = infection[row, id]
            values[row, id] = isfinite(date) ? date - means[row] : NaN
        end
    elseif kind === :infectious_duration
        for i in eachindex(values)
            start, stop = infection[i], removal[i]
            values[i] = isfinite(start) && isfinite(stop) ? stop - start : NaN
        end
    else
        throw(ArgumentError("Unknown history quantity $kind"))
    end
    return values
end

function history_event_draws(histories, kind)
    ids = axes(first(histories).infection, 2)
    fields = if kind === :infectious_duration
        (:infection, :removal)
    elseif kind === :removal_time
        (:removal,)
    else
        (:infection,)
    end
    # Label an endpoint as initial or absent only if it is so throughout.
    function has_endpoint(test, id)
        return any(field -> all(h -> all(test, view(getproperty(h, field), :, id)), histories),
                   fields)
    end
    roles = [has_endpoint(==(-Inf), id) ? :initial :
             has_endpoint(isnan, id) ? :absent : :sampled for id in ids]
    sweeps = [h.first_sweep:(h.first_sweep + size(h.infection, 1) - 1) for h in histories]
    return (; names=["$(kind)_$id" for id in ids], roles, chains=[h.seed for h in histories],
             sweeps, values=[history_event_values(h, kind) for h in histories])
end

function history_event_diagnostics(histories, sampling_seconds)
    tables = map(HISTORY_EVENT_TYPES) do kind
        draws = history_event_draws(histories, kind)
        table = Pathogen.diagnostics(draws; autocov_method=MCMCDiagnosticTools.FFTAutocovMethod())
        insertcols!(table, 1, :kind => kind, :id => collect(axes(first(draws.values), 2)))
        if isfinite(sampling_seconds) && sampling_seconds > 0
            table.bulk_per_second = table.ess_bulk ./ sampling_seconds
            table.tail_per_second = table.ess_tail ./ sampling_seconds
        else
            table.bulk_per_second = fill(missing, size(table, 1))
            table.tail_per_second = fill(missing, size(table, 1))
        end
        return table
    end
    return vcat(tables...)
end

history_median(values) = all(ismissing, values) ? missing : median(skipmissing(values))

function history_event_summary(table)
    summary = DataFrame()
    for rows in groupby(table, :kind; sort=false)
        n = size(rows, 1)
        available = findall(!ismissing, rows.rhat)
        rhats = rows.rhat[available]
        # An infinite R-hat contributes to the maximum and threshold count.
        finite_rhats = filter(isfinite, rhats)
        worst = isempty(rhats) ? missing : rows.id[available[argmax(rhats)]]
        push!(summary, (; kind=first(rows.kind), individuals=n,
               initial=count(==(:initial), rows.role), absent=count(==(:absent), rows.role),
               sampled=count(==(:sampled), rows.role), rhat_available=length(available),
               rhat_unavailable_fraction=(n - length(available)) / n,
               rhat_infinite=count(isinf, rhats),
               rhat_median=isempty(finite_rhats) ? missing : median(finite_rhats),
               rhat_p90=isempty(finite_rhats) ? missing : quantile(finite_rhats, 0.9),
               rhat_max=isempty(rhats) ? missing : maximum(rhats), worst_rhat_id=worst,
               rhat_over_1_01=count(>(1.01), rhats),
               bulk_ess_median=history_median(rows.ess_bulk),
               tail_ess_median=history_median(rows.ess_tail),
               bulk_per_second_median=history_median(rows.bulk_per_second),
               tail_per_second_median=history_median(rows.tail_per_second),
               bulk_per_second_unavailable_fraction=count(ismissing, rows.bulk_per_second) / n,
               tail_per_second_unavailable_fraction=count(ismissing, rows.tail_per_second) / n);
               promote=true)
    end
    return summary
end

# This is TV between empirical categorical distributions, conditional on
# finite infection and a known source. Zero denotes an outside acquisition.
function parent_history_diagnostics(histories)
    n = size(first(histories).infection, 2)
    nchains = length(histories)
    counts = zeros(Int, n + 1, nchains)
    known = zeros(Int, nchains)
    recipients, modes = DataFrame(), DataFrame()
    for id in 1:n
        fill!(counts, 0)
        for (chain, h) in enumerate(histories)
            acquired = 0
            for row in axes(h.infection, 1)
                isfinite(h.infection[row, id]) || continue
                acquired += 1
                parent = h.source[row, id]
                parent == -1 && continue
                0 <= parent <= n || throw(ArgumentError("Invalid source $parent for recipient $id"))
                counts[parent + 1, chain] += 1
            end
            mode_count, mode_index = findmax(view(counts, :, chain))
            known[chain] = sum(view(counts, :, chain))
            # With a tie, findmax returns the lowest source ID.
            push!(modes, (; id, seed=h.seed, draws=size(h.infection, 1),
                   finite_infections=acquired, parent_draws=known[chain],
                   parent_unavailable_fraction=acquired == 0 ? missing : 1 - known[chain] / acquired,
                   most_common_parent=known[chain] == 0 ? missing : mode_index - 1,
                   mode_fraction=known[chain] == 0 ? missing : mode_count / known[chain],
                   frozen=known[chain] < 2 ? missing : mode_count == known[chain]); promote=true)
        end

        max_tv, seed_a, seed_b = missing, missing, missing
        eligible = findall(>(0), known)
        for (i, a) in enumerate(eligible), j in (i+1):length(eligible)
            b = eligible[j]
            tv = sum(k -> abs(counts[k, a] / known[a] - counts[k, b] / known[b]),
                     axes(counts, 1)) / 2
            if ismissing(max_tv) || tv > max_tv
                max_tv, seed_a, seed_b = tv, histories[a].seed, histories[b].seed
            end
        end
        # A chain needs two observed assignments before it can count as frozen.
        observed_twice = findall(>=(2), known)
        frozen = count(c -> maximum(view(counts, :, c)) == known[c], observed_twice)
        push!(recipients, (; id, chains=nchains, chains_with_parent_draws=length(eligible),
               chains_with_two_parent_draws=length(observed_twice), frozen_chains=frozen,
               frozen_fraction=isempty(observed_twice) ? missing : frozen / length(observed_twice),
               max_tv, max_tv_seed_a=seed_a, max_tv_seed_b=seed_b); promote=true)
    end
    return recipients, modes
end

# A rare source on average can be the only plausible source in one chain.
# Scan indicators that reach the frequency cutoff in *any* chain. Keep
# complete histories only, so a missing parent cannot count as a false edge.
function source_diagnostics(histories, sampling_seconds; min_frequency=0.05)
    0 < min_frequency <= 1 || throw(ArgumentError("Expected a frequency in (0,1]"))
    n = size(first(histories).infection, 2)
    counts = zeros(Int, n + 1, length(histories))
    totals = [size(h.source, 1) for h in histories]
    edges = Tuple{Int,Int}[]
    lows, highs = Float64[], Float64[]
    for id in 1:n
        all(h -> all(isfinite, view(h.infection,:,id)) &&
                 all(>=(0), view(h.source,:,id)), histories) || continue
        fill!(counts, 0)
        for (chain,h) in enumerate(histories), j in view(h.source,:,id)
            counts[j+1,chain] += 1
        end
        for j in 0:n
            lo, hi = extrema(c -> counts[j+1,c]/totals[c], eachindex(totals))
            hi >= min_frequency || continue
            push!(edges, (j,id))
            push!(lows,lo)
            push!(highs,hi)
        end
    end
    names = ["parent_$(j)_to_$i" for (j,i) in edges]
    values = map(histories) do h
        indicators = falses(size(h.source, 1), length(edges))
        for (k,(j,i)) in enumerate(edges)
            @views indicators[:,k] .= h.source[:,i] .== j
        end
        indicators
    end
    sweeps = [h.first_sweep:(h.first_sweep+size(h.source,1)-1) for h in histories]
    draws = (; names, sweeps, values, roles=fill(:sampled,length(edges)), chains=[h.seed for h in histories])
    d = Pathogen.diagnostics(draws; autocov_method=MCMCDiagnosticTools.FFTAutocovMethod())
    insertcols!(d, 1, :source => first.(edges), :recipient => last.(edges),
                :lowest_chain_mean => lows, :highest_chain_mean => highs)
    d.bulk_per_second = d.ess_bulk ./ sampling_seconds
    d.tail_per_second = d.ess_tail ./ sampling_seconds
    return d
end

# Removal dates can move even if the infection batch never passes its
# sequence check. Count adjacent retained sweeps within each chain so
# a batch of easy removals cannot conceal that failure.
function history_movement(histories)
    table = DataFrame()
    for h in histories, field in (:infection, :removal)
        dates = getproperty(h, field)
        transitions = 0
        changed = 0
        finite = 0
        unchanged = 0
        for row in 2:size(dates, 1)
            pairs = 0
            moves = 0
            for id in axes(dates, 2)
                a, b = dates[row - 1, id], dates[row, id]
                isfinite(a) && isfinite(b) || continue
                pairs += 1
                moves += a != b
            end
            if pairs > 0
                transitions += 1
                finite += pairs
                changed += moves
                unchanged += iszero(moves)
            end
        end
        push!(table, (; seed=h.seed, field, transitions, comparable_dates=finite,
               changed_dates=changed, unchanged_sweeps=unchanged,
               change_fraction=finite == 0 ? missing : changed / finite,
               unchanged_sweep_fraction=transitions == 0 ? missing : unchanged / transitions);
              promote=true)
    end
    return table
end

function history_tables(run)
    histories = read_histories(run)
    dates = history_event_diagnostics(histories, run.sampling)
    summary = history_event_summary(dates)
    parents, modes = parent_history_diagnostics(histories)
    sources = source_diagnostics(histories, run.sampling)
    movement = history_movement(histories)
    for table in (dates, summary, parents, modes, sources, movement)
        insertcols!(table, 1, :model => run.settings["model"], :variant => run.name,
                    :run_directory => abspath(run.folder), :first_sweep => run.warmup + 1,
                    :last_sweep => run.settings["total"], :sampling_seconds => run.sampling)
    end
    return (; history_diagnostics=dates, history_summary=summary,
             parent_diagnostics=parents, parent_modes=modes, source_diagnostics=sources,
             history_movement=movement)
end

# A costlier sampler can look better simply because it had longer to run.
# Scan every recipient again up to the same measured prefixes as the scalar
# diagnostics. Load the full history of only one variant at a time.
function history_prefix(run, histories, k, label)
    stop = run.ends[k]
    n = stop - run.warmup
    series = Dict(run.folder => history_event_draws(histories, :infection_time))
    dates = table(run, stop, run.costs[k], label, series)
    partial = [(seed=h.seed, infection=view(h.infection,1:n,:), source=view(h.source,1:n,:))
               for h in histories]
    parents, _ = parent_history_diagnostics(partial)
    insertcols!(dates, 1, :id => parents.id)
    dates.max_tv = parents.max_tv
    dates.frozen_chains = parents.frozen_chains
    return dates
end

function history_budgets(output, folders)
    runs = paired_runs(folders)
    limits = [(label, last(budget_prefixes(runs; include_setup=setup)))
              for (label, setup) in (("production_cap",false), ("fit_cap",true))]
    filter!(pair -> !any(iszero, last(pair)), limits)
    tables = DataFrame[]
    if isempty(limits)
        # A previous comparison in this folder may have had a longer budget.
        # Keep the same column names but replace those old rows.
        @warn "No common history budget fits the first chunk of every run"
        run = first(runs)
        push!(tables, empty!(history_prefix(run, read_histories(run), 1, "fit_cap")))
    else
        for (i, run) in enumerate(runs)
            histories = read_histories(run)
            for (label, stops) in limits
                push!(tables, history_prefix(run, histories, stops[i], label))
            end
        end
    end
    CSV.write(joinpath(output, "history_budgets.csv"), reduce(vcat, tables))
    return nothing
end

function summarize_histories(output, folders)
    isempty(folders) && throw(ArgumentError("Provide at least one run directory"))
    FFTW.set_num_threads(1)
    results = [history_tables(run_info(abspath(folder))) for folder in folders]
    mkpath(output)
    for key in keys(first(results))
        table = reduce(vcat, [getproperty(result, key) for result in results])
        CSV.write(joinpath(output, "$key.csv"), table; missingstring="NA")
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 2 || error("Expected OUTPUT_DIRECTORY RUN_DIRECTORY...")
    summarize_histories(ARGS[1], ARGS[2:end])
end
