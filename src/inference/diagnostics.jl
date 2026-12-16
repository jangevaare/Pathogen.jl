const _DiagnosticScalar = Union{Missing, Float64}

_diagnostic_acquisition(events::Events) =
    events.exposure === nothing ? events.infection : events.exposure

function _diagnostic_number(value)
  value === missing && return missing
  value isa Real || throw(ArgumentError("Diagnostic quantities must return a real scalar or missing"))
  converted = Float64(value)
  return isfinite(converted) ? converted : missing
end

function _diagnostic_schema(draw; event_ids, parents, custom, prior_only, graph)
  risk = _parameters(draw.risk_parameters)
  substitution = draw.substitution_model === nothing ? String[] : _parameters(draw.substitution_model)
  names = [risk; substitution; "log_posterior"; "mean_infection_time"; "infection_time_span";
           "external_source_count"; "initial_count"]
  roles = fill(:sampled, length(names))
  roles[end] = :structural

  events = draw.events
  fields = filter(field -> getproperty(events, field) !== nothing, (:exposure, :infection, :removal))
  if events.exposure !== nothing
    push!(names, "mean_latency_duration")
    push!(roles, :sampled)
  end
  if events.removal !== nothing
    push!(names, "mean_infectious_duration")
    push!(roles, :sampled)
  end
  if graph
    append!(names, ["infected_count", "largest_cluster_size", "max_secondary_cases"])
    append!(roles, [:structural, :sampled, :sampled])
  end

  n = individuals(events)
  selected_times = Tuple{Symbol, Int}[]
  for id in event_ids
    id isa Integer && 1 <= id <= n ||
      throw(ArgumentError("Event individual ID must be an integer between 1 and $n"))
    for field in fields
      push!(selected_times, (field, id))
      push!(names, "$(field)_time_$id")
      time = getproperty(events, field)[id]
      push!(roles, time == -Inf ? :initial : isnan(time) ? :absent : :sampled)
    end
  end
  selected_parents = Tuple{Int, Int}[]
  for (source, recipient) in parents
    source isa Integer && recipient isa Integer && 0 <= source <= n &&
      1 <= recipient <= n && source != recipient ||
      throw(ArgumentError("Parent must be a (source, recipient) pair in the population, with source 0 for outside acquisition"))
    push!(selected_parents, (source, recipient))
    push!(names, "parent_$(source)_to_$recipient")
    date = _diagnostic_acquisition(events)[recipient]
    push!(roles, date == -Inf ? :initial : isnan(date) ? :absent : :sampled)
  end

  for name in keys(custom)
    push!(names, String(name))
    push!(roles, :sampled)
  end
  allunique(names) || throw(ArgumentError("Diagnostic quantity names must be unique"))
  for name in prior_only
    index = findfirst(==(String(name)), names)
    index === nothing && throw(ArgumentError("Unknown prior-only diagnostic quantity $name"))
    roles[index] == :sampled ||
      throw(ArgumentError("Quantity $name already describes an initial, absent or structural quantity"))
    roles[index] = :prior_only
  end
  return (names=names, roles=roles, selected_times=selected_times, selected_parents=selected_parents,
          custom=custom, graph=graph)
end

function _diagnostic_history(events, network)
  total = 0.0
  first_time = Inf
  last_time = -Inf
  infected = 0
  outside = 0
  initial = 0
  for (id, acquisition) in enumerate(_diagnostic_acquisition(events))
    if acquisition == -Inf
      initial += 1
    elseif isfinite(acquisition)
      outside += network.external[id]
      time = events.infection[id]
      if isfinite(time)
        infected += 1
        total += time
        first_time = min(first_time, time)
        last_time = max(last_time, time)
      end
    end
  end
  mean_time = infected == 0 ? missing : _diagnostic_number(total / infected)
  span = infected == 0 ? missing : _diagnostic_number(last_time - first_time)
  return (mean_time, span, outside, initial)
end

function _diagnostic_mean_duration(start_times, end_times)
  total = 0.0
  count = 0
  for (start_time, end_time) in zip(start_times, end_times)
    if isfinite(start_time) && isfinite(end_time)
      total += end_time - start_time
      count += 1
    end
  end
  return count == 0 ? missing : _diagnostic_number(total / count)
end

function _diagnostic_values!(dest, draw, schema)
  column = 1
  for i in 1:length(draw.risk_parameters)
    dest[column] = _diagnostic_number(draw.risk_parameters[i])
    column += 1
  end
  if draw.substitution_model !== nothing
    for name in propertynames(draw.substitution_model)
      dest[column] = _diagnostic_number(getproperty(draw.substitution_model, name))
      column += 1
    end
  end

  events, network = draw.events, draw.network
  for value in (_diagnostic_number(draw.log_posterior), _diagnostic_history(events, network)...)
    dest[column] = value
    column += 1
  end
  if events.exposure !== nothing
    dest[column] = _diagnostic_mean_duration(events.exposure, events.infection)
    column += 1
  end
  if events.removal !== nothing
    dest[column] = _diagnostic_mean_duration(events.infection, events.removal)
    column += 1
  end
  if schema.graph
    stats = network_statistics(network, events)
    for value in (stats.infected_count, stats.largest_cluster_size, stats.max_secondary_cases)
      dest[column] = value
      column += 1
    end
  end
  for (field, id) in schema.selected_times
    dest[column] = _diagnostic_number(getproperty(events, field)[id])
    column += 1
  end
  acquisitions = _diagnostic_acquisition(events)
  for (source, recipient) in schema.selected_parents
    if acquisitions[recipient] == -Inf
      dest[column] = missing
    elseif source == 0
      dest[column] = network.external[recipient]
    else
      dest[column] = network.internal[source, recipient]
    end
    column += 1
  end
  for f in values(schema.custom)
    dest[column] = _diagnostic_number(f(draw))
    column += 1
  end
  return dest
end

"""
    diagnostic_values(draw; event_ids=(), parents=(), custom=NamedTuple(), prior_only=(), graph=false)

Extract named scalar quantities from one draw. The draw must supply `events`,
`network`, `risk_parameters`, `substitution_model` (`nothing` for TN-ILM), and
`log_posterior`. Returns `(names, roles, values)` in quantity order. The options
match [`diagnostic_draws`](@ref). Custom functions receive the original draw,
including any additional fields supplied by the caller.
"""
function diagnostic_values(draw::NamedTuple; event_ids=(), parents=(), custom::NamedTuple=NamedTuple(),
                           prior_only=(), graph::Bool=false)
  schema = _diagnostic_schema(draw; event_ids=event_ids, parents=parents, custom=custom,
                              prior_only=prior_only, graph=graph)
  values = _diagnostic_values!(Vector{_DiagnosticScalar}(undef, length(schema.names)), draw, schema)
  return (names=schema.names, roles=schema.roles, values=values)
end

function _diagnostic_saved_draw(chain, sweep, chain_id)
  row = sweep + 1
  substitution = chain.substitution_model
  return (events=chain.events[row], network=chain.transmission_network[row],
          risk_parameters=chain.risk_parameters[row],
          substitution_model=substitution === nothing ? nothing : substitution[row],
          log_posterior=chain.log_posterior[row], sweep=sweep, chain=chain_id)
end

function _diagnostic_sweeps(chains, burnin)
  isempty(chains) && throw(ArgumentError("Start at least one chain before requesting diagnostics"))
  burnin >= 0 || throw(ArgumentError("burnin must be nonnegative"))
  all(chain -> burnin < length(chain), chains) ||
    throw(ArgumentError("burnin must leave at least one completed sweep in each chain"))
  return [(Int(burnin) + 1):length(chain) for chain in chains]
end

"""
    diagnostic_draws(mcmc; burnin=0, event_ids=(), parents=(), custom=NamedTuple(),
                     prior_only=(), graph=false)
    diagnostic_draws(chains; kwargs...)

Extract unthinned scalar draws for every chain. Returns names and roles for
the quantities, chain IDs, completed sweep ranges, and a vector of draw ×
quantity matrices. `result.values[c][d, q]` is the value of quantity `q`
at sweep `result.sweeps[c][d]` of chain `result.chains[c]`. Each chain keeps
its full retained length. With initialization stored in row 1, the first
retained row is `burnin + 2`. The legacy `summary` starts at `burnin + 1`.

Default quantities are risk and substitution parameters, joint log posterior,
mean and span of finite infection times among cases acquired during follow-up,
outside acquisitions, initial cases, and mean durations between finite
endpoints for modelled transitions. `event_ids` selects individual event times.
`parents` holds `(source, recipient)` pairs, with source 0 for an outside
acquisition. Initial recipients have missing parent indicators. An absent
edge for any other recipient has an indicator of 0. `graph=true` adds the
per-draw case count, largest weakly connected cluster, and maximum secondary
cases from [`network_statistics`](@ref).

Pass custom scalars as a named tuple such as
`custom=(finite_infections=draw -> count(isfinite, draw.events.infection),)`.
Return a real number or `missing`. The draw exposes `events`, `network`,
`risk_parameters`, `substitution_model`, `log_posterior`, `sweep`, and `chain`.
These are references to retained history. Custom functions should treat them
as read-only. Nonfinite scalars are represented by `missing`. The quantity
roles distinguish directly sampled quantities, initial times and parents,
structural counts, and any names explicitly marked `prior_only`.
"""
diagnostic_draws(mcmc::MCMC; kwargs...) = diagnostic_draws(mcmc.markov_chains; kwargs...)

function diagnostic_draws(chains::AbstractVector{<:MarkovChain}; burnin::Integer=0, event_ids=(),
                          parents=(), custom::NamedTuple=NamedTuple(), prior_only=(), graph::Bool=false)
  sweeps = _diagnostic_sweeps(chains, burnin)
  ids = collect(1:length(chains))
  schema = _diagnostic_schema(_diagnostic_saved_draw(first(chains), 0, first(ids));
                              event_ids=event_ids, parents=parents, custom=custom,
                              prior_only=prior_only, graph=graph)
  values = [Matrix{_DiagnosticScalar}(undef, length(range), length(schema.names)) for range in sweeps]
  for (chain_id, chain) in zip(ids, chains)
    for (row, sweep) in enumerate(sweeps[chain_id])
      draw = _diagnostic_saved_draw(chain, sweep, chain_id)
      _diagnostic_values!(view(values[chain_id], row, :), draw, schema)
    end
  end
  return (names=schema.names, roles=schema.roles, chains=ids, sweeps=sweeps, values=values)
end

function _diagnostic_event_changes(previous, current)
  changed = 0
  finite = 0
  for field in (:exposure, :infection, :removal)
    times = getproperty(current, field)
    times === nothing && continue
    for (old, new) in zip(getproperty(previous, field), times)
      if isfinite(old) || isfinite(new)
        finite += 1
        changed += old != new
      end
    end
  end
  return changed, finite
end

function _diagnostic_parent(network, recipient)
  network.external[recipient] && return 0
  internal = network.internal
  sources, present = rowvals(internal), nonzeros(internal)
  for entry in nzrange(internal, recipient)
    present[entry] && return sources[entry]
  end
  return -1
end

"""
    diagnostic_movement(mcmc; burnin=0)
    diagnostic_movement(chains; burnin=0)

Return observed movement per chain, comparing each retained sweep with its
immediate predecessor. Event change fractions use timestamps finite in
either draw and average over sweeps with at least one finite timestamp.
Parent changes count recipients whose outside/internal/no-parent assignment
changed. The table also reports the fraction of sweeps with changes to the
network, risk parameters or substitution parameters. The latter is missing
for TN-ILM. Proposal counts and acceptance rates cannot be recovered from
saved states alone.
"""
diagnostic_movement(mcmc::MCMC; kwargs...) = diagnostic_movement(mcmc.markov_chains; kwargs...)

function diagnostic_movement(chains::AbstractVector{<:MarkovChain}; burnin::Integer=0)
  sweeps = _diagnostic_sweeps(chains, burnin)
  table = DataFrame(chain=Int[], draws=Int[], mean_event_change_fraction=_DiagnosticScalar[],
                    no_event_change_fraction=Float64[], network_change_fraction=Float64[],
                    mean_changed_parents=Float64[], risk_change_fraction=Float64[],
                    substitution_change_fraction=_DiagnosticScalar[])
  for (id, (chain, retained)) in enumerate(zip(chains, sweeps))
    event_fraction_sum = 0.0
    event_fraction_count = 0
    no_event_change = network_changes = parent_changes = risk_changes = substitution_changes = 0
    for sweep in retained
      previous = _diagnostic_saved_draw(chain, sweep - 1, id)
      current = _diagnostic_saved_draw(chain, sweep, id)
      changed, finite = _diagnostic_event_changes(previous.events, current.events)
      if finite > 0
        event_fraction_sum += changed / finite
        event_fraction_count += 1
      end
      no_event_change += changed == 0
      changes = count(j -> _diagnostic_parent(previous.network, j) !=
                           _diagnostic_parent(current.network, j), eachindex(current.network.external))
      parent_changes += changes
      network_changes += changes > 0
      risk_changes += any(i -> previous.risk_parameters[i] != current.risk_parameters[i],
                          1:length(current.risk_parameters))
      if current.substitution_model !== nothing
        substitution_changes += any(name -> getproperty(previous.substitution_model, name) !=
                                            getproperty(current.substitution_model, name),
                                    propertynames(current.substitution_model))
      end
    end
    n = length(retained)
    event_fraction = event_fraction_count == 0 ? missing : event_fraction_sum / event_fraction_count
    substitution_fraction = chain.substitution_model === nothing ? missing : substitution_changes / n
    push!(table, (id, n, event_fraction, no_event_change / n, network_changes / n,
                  parent_changes / n, risk_changes / n, substitution_fraction))
  end
  return table
end

"""
    diagnostics(mcmc; burnin=0, event_ids=(), parents=(), custom=NamedTuple(),
                prior_only=(), graph=false, maxlag=nothing, autocov_method=AutocovMethod())
    diagnostics(result; maxlag=nothing, autocov_method=AutocovMethod())

Summarize the named quantities from [`diagnostic_draws`](@ref). Load
MCMCDiagnosticTools.jl on Julia 1.10 or later to enable this method. The table
reports the pooled mean and 2.5%, 50%, and 97.5% quantiles of finite draws,
rank-normalized split R-hat, bulk and tail ESS, and MCSE of the mean.

Chain diagnostics require equal retained lengths, at least ten sweeps per
chain, and complete, varying values for the quantity. A single chain gets
ESS and MCSE with R-hat missing. Constant or incomplete quantities still
get descriptive summaries when finite values exist. Chains that stay
fixed at different values are flagged as `disagreeing_constants`.
The `unchanged_chains` count and `change_fraction` compare adjacent retained
values within each chain. These counts can expose a rarely changing parent
even when its R-hat is near one. They exclude the transition into the first
retained draw. Quantile-based diagnostics can be undefined for tied values.
The estimators split chains internally and can omit a middle draw from
odd-length chains. The maximum autocovariance lag defaults to the available
split length. For long chains, `autocov_method=MCMCDiagnosticTools.FFTAutocovMethod()`
can use a separately loaded FFT implementation.
"""
function diagnostics end
