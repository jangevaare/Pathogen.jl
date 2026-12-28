"""
    selected_histories(fit; burnin=1, thin=1)
    selected_histories(result::PosteriorResult)

Return the complete outbreaks behind a summary in their original order.
Each row gives its chain and sweep or particle and ancestor in `key`, its
`weight`, `logweight` and read-only `state`. A tempered run contributes only
cold draws. A particle population uses all particles and their own weights.
Passing a result preserves its original selection, including draws in which
the answer is undefined. No new dates or parents are drawn.
"""
function selected_histories(fit::MCMC; burnin=1, thin=1)
  retained = collect(_retained(fit, burnin, thin))
  isempty(retained) && throw(ArgumentError("Retain complete histories before asking for trajectories."))
  weight = inv(length(retained))
  return [(; key=(; chain, sweep), weight, logweight=log(weight), state=draw.state)
          for (chain, sweep, draw) in retained]
end
selected_histories(fit::TemperedMCMC; kwargs...) = selected_histories(fit.cold; kwargs...)

function selected_histories(fit::ParticleFit)
  return [(; key=(particle=i, ancestor=fit.ancestors[i]), weight=fit.weights[i],
           logweight=fit.logweights[i], state=draw.state) for (i, draw) in enumerate(fit.draws)]
end

function selected_histories(result::PosteriorResult)
  return [(; key=_draw_key(result.fit, row), weight=row.weight, logweight=row.logweight,
           state=_draw_at(result.fit, row).state) for row in eachrow(result.draws)]
end

"""
    outbreak_measures(history)

Count people and acquisition episodes during follow-up. The first
acquisition date excludes infections already present at entry. Peak
prevalence includes infectious people at entry. Its date is the first
time the maximum was reached, or `missing` if nobody was infectious.
Compute these measures separately within each draw before summarizing.
"""
function outbreak_measures(history::History)
  graph = history.graph
  people = BitSet()
  episodes = 0
  first_acquisition = missing
  prevalence = count(state -> state in graph.infectious, history.initial)
  peak = prevalence
  peak_time = iszero(peak) ? missing : first(history.window)
  for (k, event) in enumerate(history)
    edge = transition(graph, event.transition)
    if edge.acquisition
      push!(people, event.individual)
      episodes += 1
      ismissing(first_acquisition) && (first_acquisition = event.time)
    end
    prevalence += (edge.to in graph.infectious) - (edge.from in graph.infectious)
    # A right-continuous state includes every jump at the same instant.
    k < length(history) && history.events[k+1].time == event.time && continue
    if prevalence > peak
      peak, peak_time = prevalence, event.time
    end
  end
  return (; people=length(people), episodes, first_acquisition, peak, peak_time)
end

function _trajectory_values(history, quantity, state, grid)
  if quantity === :incidence
    # Count every acquisition, regardless of its origin. There is no need
    # to augment an ILM with transmission links just to count new episodes.
    return episode_incidence(history, grid; external=:local).local_cases
  end
  quantity === :prevalence || throw(ArgumentError("Specify :prevalence or :incidence"))
  state === nothing || state in history.graph.states || throw(ArgumentError("Unknown state $state"))
  included(x) = state === nothing ? x in history.graph.infectious : state === x
  count_now = count(included, history.initial)
  counts = Int[]
  cursor = 1
  for time in grid
    while cursor <= length(history) && history.events[cursor].time <= time
      edge = transition(history.graph, history.events[cursor].transition)
      count_now += included(edge.to) - included(edge.from)
      cursor += 1
    end
    push!(counts, count_now)
  end
  return counts
end

"""
    epidemic_trajectory(fit_or_result; quantity=:prevalence, state=nothing,
                        times=nothing, level=0.95, examples=0)

Compute the weighted mean and equal-tail pointwise credible band over
the same saved histories as [`selected_histories`](@ref). Prevalence
counts infectious people at each time unless `state` selects one stage.
Incidence counts new episodes in each `(left, right]` interval. Both
are counts, so no person-time denominator is implied. Provide a grid with
`times`, or use the default of 100 equal intervals across follow-up.

The returned `table` includes the observation times or bin edges. For
context, `paths` holds up to `examples` complete curves in storage order.
Impossible particles are excluded. Finite log weights remain eligible
even when the ordinary probability rounds to zero. The band is pointwise.
Use [`outbreak_measures`](@ref) on each history
to study peak timing, which can differ from the peak of the mean curve.
"""
function epidemic_trajectory(source; quantity=:prevalence, state=nothing, times=nothing,
                             level=0.95, examples::Integer=0, selection...)
  tail = _credible_tail(level)
  examples >= 0 || throw(ArgumentError("Use a nonnegative number of example curves"))
  quantity === :incidence && state !== nothing &&
    throw(ArgumentError("Incidence counts new episodes. Select a state for prevalence only."))
  rows = selected_histories(source; selection...)
  # Keep every row in the source table for auditing. Only supported
  # histories can supply an example curve or contribute to a band.
  filter!(row -> isfinite(row.logweight), rows)
  isempty(rows) && throw(ArgumentError("No supported histories are available for these curves."))
  start, stop = first(rows).state.history.window
  grid = times === nothing ? collect(range(start, stop; length=101)) : _bin_edges(times)
  start <= first(grid) && last(grid) <= stop || throw(ArgumentError("Use times within follow-up"))
  weights = [row.weight for row in rows]
  counts = [_trajectory_values(row.state.history, quantity, state, grid) for row in rows]
  table = quantity === :incidence ? DataFrame(left=grid[1:end-1], right=grid[2:end]) :
                                    DataFrame(time=grid)
  averages, lower, upper = Float64[], Int[], Int[]
  for k in eachindex(first(counts))
    values = [path[k] for path in counts]
    order = sortperm(values)
    cumulative = cumsum(weights[order])
    cumulative[end] = 1.0
    push!(averages, sum(values .* weights))
    push!(lower, values[order[searchsortedfirst(cumulative, tail)]])
    push!(upper, values[order[searchsortedfirst(cumulative, 1-tail)]])
  end
  table.mean, table.lower, table.upper = averages, lower, upper
  paths = [(key=rows[i].key, counts=counts[i]) for i in 1:min(examples, length(rows))]
  return (; table, paths, quantity, state, level, window=(start, stop))
end

"""
    transmission_probabilities(fit_or_result; episode=1)

Give the probability of each source, including source zero for an
outside introduction, conditional on the recipient's selected episode
existing. `occurrence` gives its denominator. The joint probability is
also reported. Rows give marginal answers and cannot be assembled into
a single outbreak. Use [`realizations`](@ref) for compatible whole networks.
"""
function transmission_probabilities(source; episode::Integer=1, selection...)
  episode > 0 || throw(ArgumentError("Use a positive episode number"))
  fit = _analysis_fit(source isa PosteriorResult ? source.fit : source)
  model = fit.problem.model
  _require_sources(model)
  n = length(model.initial)
  occurrence = fill(-Inf, n)
  joint = fill(-Inf, n+1, n)
  for row in selected_histories(source; selection...)
    isfinite(row.logweight) || continue
    history = row.state.history
    counts = zeros(Int, n)
    chosen = Set{EpisodeID}()
    for event in acquisitions(history)
      i = event.individual
      counts[i] += 1
      counts[i] == episode || continue
      push!(chosen, EpisodeID(i, event.id))
      occurrence[i] = _report_logadd(occurrence[i], row.logweight)
    end
    isempty(chosen) && continue
    function accumulate_link(child, parent, logprobability)
      i, j = child.individual, parent === nothing ? 0 : parent.individual
      joint[j+1,i] = _report_logadd(joint[j+1,i], row.logweight+logprobability)
    end
    if row.state.transmissions === nothing
      _each_source(model, history, row.state.parameters) do child, options
        if child in chosen
          for (parent, logprobability) in options
            accumulate_link(child, parent, logprobability)
          end
        end
        return true
      end
    else
      for link in row.state.transmissions
        link.child in chosen && accumulate_link(link.child, link.source, 0.0)
      end
    end
  end
  return DataFrame([(; recipient=i, episode, source=j,
                    probability=occurrence[i] == -Inf ? missing : exp(joint[j+1,i]-occurrence[i]),
                    occurrence=exp(occurrence[i]), log_occurrence=occurrence[i],
                    joint_probability=exp(joint[j+1,i])) for i in 1:n for j in 0:n])
end

"""
    epidemic_trajectory(history::History; quantity=:prevalence, state=nothing, times=nothing)

Count people in a given state or new episodes in one complete history.
With no grid, prevalence is reported at entry, after every change and at
the end of follow-up. Incidence uses the same bins as for a collection
of histories. A single trajectory has no posterior uncertainty band.
"""
function epidemic_trajectory(history::History; quantity=:prevalence, state=nothing, times=nothing)
  start, stop = history.window
  if quantity === :incidence
    isnothing(state) || throw(ArgumentError("Select a state for prevalence only."))
    grid = isnothing(times) ? collect(range(start, stop; length=101)) : _bin_edges(times)
    table = DataFrame(left=grid[1:end-1], right=grid[2:end])
  else
    grid = isnothing(times) ? unique([start; getfield.(history.events, :time); stop]) : _bin_edges(times)
    table = DataFrame(time=grid)
  end
  start <= first(grid) && last(grid) <= stop || throw(ArgumentError("Use times within follow-up"))
  table.count = _trajectory_values(history, quantity, state, grid)
  return (; table, quantity, state, window=history.window)
end

# A result fixes its sample even if a chain later continues. Its rows are
# ordered first by chain and then by sweep. Search just the selected chain
# so visiting each saved outbreak does not require rescanning every row.
function _in_result(result, selected)
  rows, key = result.draws, selected.key
  if result.fit isa ParticleFit
    index = key.particle
  else
    group = searchsorted(rows.chain, key.chain)
    isempty(group) && return false
    position = searchsortedfirst(view(rows.sweep, group), key.sweep)
    position > length(group) && return false
    index = group[position]
  end
  index in axes(rows,1) || return false
  row = rows[index,:]
  return _draw_key(result.fit,row) == key && row.weight == selected.weight &&
         row.logweight == selected.logweight
end

"""
    saved_outbreak(source, selected)

Inspect one row of `selected_histories(source)` as a complete outbreak.
Use the fit or posterior result that supplied this row. The saved key,
state and result selection must still match.
Reconstruct the genealogy from that state's own links when dated sequences
are present. A marginal fit has no assigned links. Use `realizations` with
an explicit random number generator to add them for illustration.
"""
function saved_outbreak(source, selected)
  run = source isa PosteriorResult ? source.fit : source
  key = selected.key
  expected = run isa ParticleFit ? (:particle,:ancestor) : (:chain,:sweep)
  keys(key) == expected && isfinite(selected.logweight) ||
    throw(ArgumentError("Choose a supported history from selected_histories(source)."))
  state = _draw_at(run,key).state
  state === selected.state ||
    throw(ArgumentError("This history does not belong to the supplied fit."))
  if source isa PosteriorResult
    _in_result(source,selected) ||
      throw(ArgumentError("This history was not part of the selected posterior sample."))
  elseif source isa ParticleFit
    source.logweights[key.particle] == selected.logweight &&
      source.weights[key.particle] == selected.weight ||
      throw(ArgumentError("The selected particle has a different weight in this population."))
  end
  fit = _analysis_fit(run)
  links = state.transmissions
  provenance = isnothing(links) ? :unavailable : :retained
  forest = fit.model isa EpidemicModel{PhyloILM} ? genealogy(fit, state) : nothing
  return OutbreakRealization(selected.key, selected.weight, selected.logweight, state,
                             links, forest, provenance, :all, 1., 0., missing)
end
