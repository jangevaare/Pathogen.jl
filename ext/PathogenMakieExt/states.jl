# A coloured cell is a snapshot at one query time. Give sparse queries
# their own tick marks and keep the first and last visits inside the axis.
function _state_edges(times, window)
  if length(times) == 1
    half = (last(window) - first(window)) / 100
    return [only(times)-half, only(times)+half]
  end
  return [first(times); (times[1:end-1] .+ times[2:end]) ./ 2; last(times)]
end

_state_visits!(plots, ax, law, data, rows, edges) = nothing
function _state_visits!(plots, ax, law::IndependentObservations, data, rows, edges)
  for (channel, values) in zip(law.laws, data)
    _state_visits!(plots, ax, channel, values, rows, edges)
  end
end

function _state_visits!(plots, ax, law::VisitSchedule, data, rows, edges)
  for (status, marker, label) in ((true, :cross, "Positive"), (false, :hline, "Negative"),
                                  (missing, :xcross, "Missed"))
    visits = [Point2d(t, rows[i]) for ((i,t), value) in zip(law.visits, data)
              if isequal(value, status) && haskey(rows,i) && first(edges) <= t <= last(edges)]
    isempty(visits) && continue
    # A dark outline keeps the marks legible on both ends of the scale.
    push!(plots, scatter!(ax, visits; marker, label, color=:white, markersize=15,
                          strokecolor=:black, strokewidth=1.5))
  end
end

# Separate two ways of being susceptible in a recurrent process. Keep
# the original state intact in the table and in the roster heatmap.
function _state_series(table, graph, person)
  selected = table[table.person .== person, :]
  series = NamedTuple[]
  for state in graph.states
    rows = selected[selected.state .== state, :]
    label = graph.labels[state]
    color = _stage_colour(graph, state)
    susceptible = any(edge -> edge.from === state && edge.acquisition, graph.transitions)
    if susceptible && any(edge -> edge.to === state, graph.transitions)
      push!(series, (; state, had_episode=false, label="$label before infection",
                      color, values=rows.without_episode))
      push!(series, (; state, had_episode=true, label="$label after infection",
                      color="#B2B2B2", values=rows.with_episode))
    else
      push!(series, (; state, had_episode=nothing, label, color, values=rows.probability))
    end
  end
  return series
end

function _person_probabilities!(layout, row, series, name, times, edges, stacked)
  sparse = length(times) <= 12
  subtitle = stacked ? "Stacked state probabilities" : "State probabilities"
  ax = _history_axis(layout[row,1]; title=question_lines(name, 20), subtitle,
                     ylabel="Probability", yticks=PROBABILITY_TICKS)
  # Hold each probability until the next query. A diagonal would suggest
  # intermediate values that no one measured.
  x = sparse ? times : repeat(times; inner=2)[2:end]
  baseline = zeros(length(x))
  markers = (:circle, :rect, :utriangle, :diamond, :dtriangle)
  styles = (:solid, :dash, :dot, :dashdot)
  for (i, group) in enumerate(series)
    color, label = group.color, group.label
    y = sparse ? group.values : repeat(group.values; inner=2)[1:end-1]
    marker = markers[mod1(i, length(markers))]
    if stacked
      if sparse
        width = length(times) == 1 ? 0.6 * diff(edges)[1] :
                                     0.65 * minimum(diff(times))
        barplot!(ax, times, baseline .+ y; fillto=baseline, width, color, label)
      else
        band!(ax, x, baseline, baseline .+ y; color, label)
      end
      baseline = baseline .+ y
    elseif sparse
      scatter!(ax, times, y; color, label, marker, markersize=11)
    else
      lines!(ax, x, y; color, label, linewidth=2.6, linestyle=styles[mod1(i, length(styles))])
    end
  end
  ylims!(ax, -0.05, 1.05)
  Legend(layout[row+1,1:2], ax; orientation=:horizontal, framevisible=false, labelsize=13,
         nbanks=cld(length(series), 2))
  return ax
end

function _person_paths!(layout, row, examples, person, series)
  names = [hasproperty(e.key, :chain) ? "Chain $(e.key.chain)\nSweep $(e.key.sweep)" :
           "Particle $(e.key.particle)\nAncestor $(e.key.ancestor)" for e in examples]
  ax = _history_axis(layout[row,1]; title="Possible paths",
                     subtitle="Numbers mark new episodes",
                     yticks=(eachindex(names), names), yreversed=true, ygridvisible=false)
  segments = [Point2d[] for _ in series]
  labels, positions = String[], Point2d[]
  markers, numbers = Point2d[], String[]
  for (row, example) in enumerate(examples)
    left, right = example.state.history.window
    _state_intervals(example.state.history, person) do start, stop, state, had_episode, next_episode
      group = findfirst(series) do g
        g.state === state && (isnothing(g.had_episode) || g.had_episode == had_episode)
      end
      push!(segments[group], Point2d(start, row), Point2d(stop, row))
      # Short state names also work in a monochrome printout. Leave
      # space around the episode numbers on brief visits to a state.
      if stop-start >= 0.15 * (right-left) && length(string(state)) <= 3
        push!(positions, Point2d((start+stop)/2, row))
        push!(labels, string(state))
      end
      if !isnothing(next_episode)
        push!(markers, Point2d(stop, row))
        push!(numbers, string(next_episode))
      end
    end
  end
  for (group, points) in zip(series, segments)
    isempty(points) || linesegments!(ax, points; color=group.color, linewidth=10)
  end
  isempty(labels) || text!(ax, positions; text=labels, align=(:center,:bottom),
                           offset=(0,6), fontsize=11)
  _episode_numbers!(ax, markers, numbers)
  ylims!(ax, length(names)+0.5, 0.5)
  return ax
end

function Pathogen.stateplot!(panel, source::Ensemble; state=nothing, people=nothing, person=nothing,
    times=nothing, stacked=false, examples=nothing, labels=nothing, axis=(;), selection...)
  records = _observations(source)
  graph = records.model.graph
  isnothing(state) || state in graph.states || throw(ArgumentError("Unknown state $state"))
  source isa PosteriorResult && !isempty(selection) &&
    throw(ArgumentError("The result already identifies the selected histories."))
  if !isnothing(examples)
    examples isa RealizationSet && !isnothing(person) ||
      throw(ArgumentError("Choose a person and pass examples selected with realizations."))
    run = source isa PosteriorResult ? source.fit : source
    examples.result.fit === run || throw(ArgumentError("Choose paths from this fit."))
    if source !== examples.result
      original = selected_histories(examples.result)
      current = selected_histories(source; selection...)
      length(original) == length(current) && all(a.key == b.key && a.logweight == b.logweight
        for (a,b) in zip(original, current)) ||
        throw(ArgumentError("Use the same saved histories for the probabilities and the paths."))
    end
  end
  table = state_probabilities(source; people, times, selection...)
  roster = unique(table.person)
  grid = unique(table.time)
  rows = Dict(i => row for (row,i) in enumerate(roster))
  isnothing(person) || haskey(rows,person) ||
    throw(ArgumentError("Include the selected person in people."))
  names = _roster_names(length(records.model.initial), labels, records.model.population)
  selected = table.state .== something(state, first(graph.states))
  values = isnothing(state) ? table.infectious[selected] : table.probability[selected]
  cells = reshape(values, length(grid), length(roster))
  layout = GridLayout(panel)
  title = isnothing(state) ? "Who was infectious?" : "Who was in state $(graph.labels[state])?"
  description = source isa PosteriorResult && _illustrative(source) ?
                "Illustrative histories" : "Probability from saved histories"
  edges = _state_edges(grid, records.model.window)
  overview = _history_axis(layout[1,1]; title, subtitle="$description at the nearest requested time",
                           yticks=(eachindex(roster), question_lines.(names[roster], 14)),
                           yreversed=true, xgridvisible=false, ygridvisible=false, axis)
  heatmap = heatmap!(overview, edges, 0.5:1:length(roster)+0.5, cells;
                     colormap=:viridis, colorrange=(0.,1.))
  Colorbar(layout[1,2], heatmap; ticks=PROBABILITY_TICKS, ticklabelsize=12)
  ylims!(overview, length(roster)+0.5, 0.5)
  if !isnothing(person)
    row = rows[person]
    hlines!(overview, [row-0.48, row+0.48]; color=:white, linewidth=2.5)
    hlines!(overview, [row-0.48, row+0.48]; color=:black, linewidth=1, linestyle=:dash)
  end
  visits = Any[]
  _state_visits!(visits, overview, records.law, records.data, rows, edges)
  isempty(visits) || Legend(layout[2,1:2], overview; orientation=:horizontal, framevisible=false,
                             unique=true, labelsize=13)
  panels = [overview]
  probabilities = paths = nothing
  if !isnothing(person)
    # A roster row needs room for a name, a path row for its draw ID.
    rowsize!(layout, 1, Auto(max(1, length(roster)/6)))
    series = _state_series(table, graph, person)
    # With hard report bounds there is no visit legend. Do not leave
    # a flexible, empty row between the heatmap and the selected case.
    detail = isempty(visits) ? 2 : 3
    probabilities = _person_probabilities!(layout, detail, series, names[person], grid, edges, stacked)
    push!(panels, probabilities)
    if !isnothing(examples)
      paths = _person_paths!(layout, detail+2, examples, person, series)
      rowsize!(layout, detail+2, Auto(max(1, length(examples)/3)))
      push!(panels, paths)
    end
    linkxaxes!(panels...)
  end
  padding = 0.03 * (last(edges) - first(edges))
  if stacked && 1 < length(grid) <= 12
    padding = max(padding, 0.35 * minimum(diff(grid)))
  end
  for ax in panels
    xlims!(ax, first(edges)-padding, last(edges)+padding)
    length(grid) <= 8 && (ax.xticks[] = grid)
  end
  # All panels share time. Keep the caller's units on the bottom axis.
  length(panels) > 1 && (overview.xlabel[] = "")
  last(panels).xlabel[] = get(axis,:xlabel,"Study time")
  return (; overview, heatmap, visits, probabilities, paths, table)
end

function Pathogen.stateplot(source::Ensemble; person=nothing, people=nothing, examples=nothing,
                            size=nothing, figure=(;), options...)
  n = isnothing(people) ? length(_study_fit(source).model.initial) : length(people)
  height = max(330, 160 + 28n) + (isnothing(person) ? 0 : 280) +
           (isnothing(examples) ? 0 : max(240, 100 + 62 * length(examples)))
  canvas = Figure(; merge((; size=something(size, (850, height))), figure)...)
  stateplot!(canvas[1,1], source; person, people, examples, options...)
  return canvas
end
