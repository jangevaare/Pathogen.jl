# All panels reuse the same episode identities. In particular an entry
# episode and a later infection of the same person have distinct nodes.
function _episode_positions(history)
  positions = Dict{EpisodeID,NamedTuple{(:time,:number),Tuple{Float64,Int}}}()
  for (person, state) in enumerate(history.initial)
    if state in history.graph.episode_states
      positions[EpisodeID(person,0)] = (time=first(history.window), number=0)
    end
    for (number, event) in enumerate(acquisitions(history, person))
      positions[EpisodeID(person,event.id)] = (time=event.time, number=number)
    end
  end
  return positions
end

function _example_heading(example)
  key = example.key
  date = hasproperty(key, :chain) ? "Chain $(key.chain), sweep $(key.sweep)" :
                                    "Particle $(key.particle), ancestor $(key.ancestor)"
  example.stratum === :all && return date
  return "$date   ·   $(example.stratum) group $(_history_probability(example.log_probability))"
end

function _no_history_data!(panel, title, message, axis)
  ax = _history_axis(panel; title, axis)
  hidedecorations!(ax)
  hidespines!(ax)
  text!(ax, 0.5, 0.5; space=:relative, align=(:center,:center), text=message, fontsize=13)
  return ax
end

function _source_arrow!(ax, x1, y1, x2, y2, color)
  # Stop before the child marker so that even a short link keeps a
  # visible arrowhead. The marker itself shows the acquisition date.
  dx, dy = 0.82*(x2-x1), 0.82*(y2-y1)
  lines!(ax, [x1+dx, x2], [y1+dy, y2]; color, linewidth=1.8)
  arrows2d!(ax, [x1], [y1], [dx], [dy]; color, shaftwidth=1.8, tipwidth=9, tiplength=10)
end

_realized_links(source::OutbreakRealization) = source.links
_realized_links(source::EpidemicState) = source.transmissions
_realized_links(source) = source.state.transmissions

function Pathogen.transmissionplot!(panel, source::Union{OutbreakRealization,EpidemicState,HistoryDraw,Simulation};
    labels=nothing, person=nothing, episode=1, time=nothing,
    title="Where did each episode begin?", axis=(;))
  links = _realized_links(source)
  if links === nothing
    return _no_history_data!(panel, title, "This history has no assigned sources.", axis)
  end
  history = _as_history(source)
  population = source isa Simulation ? source.model.population : nothing
  names = _roster_names(length(history.initial), labels, population)
  augmented = source isa OutbreakRealization && source.provenance === :augmented
  subtitle = augmented ? "Sources added for this example   ·   E = entry episode" :
                         "Recorded sources in this draw   ·   E = entry episode"
  ax = _roster_axis(panel, [names; "Outside"], history.window; person, title, axis, subtitle)
  positions = _episode_positions(history)
  outside = length(names) + 1
  for link in links
    destination = positions[link.child]
    if link.source === nothing
      _source_arrow!(ax, destination.time, outside, destination.time, link.child.individual, colour(2))
      scatter!(ax, [destination.time], [outside]; marker=:diamond, markersize=13, color=colour(2))
    else
      origin = positions[link.source]
      _source_arrow!(ax, origin.time, link.source.individual, destination.time, link.child.individual, colour(1))
    end
  end
  for (id, position) in positions
    selected = id.individual == person && position.number == episode
    border = selected ? colour(2) : colour(1)
    scatter!(ax, [position.time], [id.individual]; marker=:circle, markersize=21, color=:white,
             strokecolor=border, strokewidth=selected ? 3 : 1.5)
    label = iszero(position.number) ? "E" : string(position.number)
    text!(ax, position.time, id.individual; text=label, align=(:center,:center), color=:black, fontsize=11)
  end
  _clock!(ax, time)
  return ax
end

# A matrix describes separate marginal probabilities. Giving the
# denominator beside each recipient prevents a rare second episode from
# looking as well supported as a first episode in every sampled history.
function Pathogen.transmissionplot!(panel, source::Ensemble; episode=1, labels=nothing,
    title="Possible sources of episode $episode", axis=(;), selection...)
  probabilities = transmission_probabilities(source; episode, selection...)
  population = _observations(source).model.population
  n = nrow(population.risks)
  names = _roster_names(n, labels, population)
  values = fill(NaN, n+1, n)
  recipients = copy(names)
  for row in eachrow(probabilities)
    recipients[row.recipient] = "$(names[row.recipient])  $(_history_probability(row.log_occurrence))"
    values[row.source+1,row.recipient] = coalesce(row.probability, NaN)
  end
  ax = _history_axis(panel; title, xlabel="Source, given the episode occurred",
    ylabel="Recipient and probability of episode", yticks=(1:n, recipients),
    xticks=(1:n+1, ["Outside"; names]), yreversed=true, axis,
    subtitle="Separate probabilities for each recipient   ·   Grey = undefined")
  heatmap!(ax, 1:n+1, 1:n, values; colorrange=(0,1), colormap=[:white, colour(1)], nan_color=:lightgrey)
  if n <= 12
    for i in axes(values, 1), j in axes(values, 2)
      v = values[i,j]
      text!(ax, i, j; text=isnan(v) ? "—" : percentage(v), align=(:center,:center),
            fontsize=12, color=v >= 0.67 ? :white : :black)
    end
  end
  return ax
end

function Pathogen.transmissionplot(source::Ensemble; size=(760,480), figure=(;), options...)
  canvas = Figure(; merge((; size), figure)...)
  ax = transmissionplot!(canvas[1,1], source; options...)
  Colorbar(canvas[1,2], first(ax.scene.plots); label="Probability")
  return canvas
end
Pathogen.transmissionplot(source; options...) = _history_figure(transmissionplot!, source; options...)

# Assign sample rows in tree traversal order so that sister branches
# remain adjacent. Multiple introductions may have independent roots.
function _genealogy_rows!(ax, part, names, labels, positions, person, episode)
  samples = Dict(node=>sample for (sample,node) in part.leaves)
  rows = Dict{Int,Float64}()
  dates = Dict{Int,Float64}(1=>part.root)
  tree = part.tree
  pending = [1]
  visited = Int[]
  while !isempty(pending)
    node = pop!(pending)
    push!(visited, node)
    for branch in tree.nodes[node].out
      edge = tree.branches[branch]
      dates[edge.target] = dates[node] + edge.length
      push!(pending, edge.target)
    end
    if haskey(samples, node)
      sample = samples[node]
      id = part.episodes[sample]
      number = positions[id].number
      suffix = number == 0 ? "entry" : "episode $number"
      push!(labels, "$(names[id.individual]) · $suffix · sample $sample")
      rows[node] = length(labels)
      selected = id.individual == person && number == episode
      scatter!(ax, [dates[node]], [rows[node]]; marker=:diamond, color=selected ? colour(2) : colour(3),
               markersize=selected ? 16 : 11)
    end
  end
  for node in reverse(visited)
    haskey(rows, node) && continue
    children = [tree.branches[b].target for b in tree.nodes[node].out]
    isempty(children) && continue
    top, bottom = extrema(rows[c] for c in children)
    rows[node] = (top+bottom)/2
    lines!(ax, fill(dates[node], 2), [top,bottom]; color=colour(3), linewidth=1.8)
    for child in children
      lines!(ax, [dates[node],dates[child]], fill(rows[child], 2); color=colour(3), linewidth=1.8)
    end
  end
  return extrema(values(dates))
end

function Pathogen.genealogyplot!(panel, example::OutbreakRealization; labels=nothing,
    title="When did the sampled lineages diverge?", axis=(;), person=nothing, episode=1, time=nothing)
  forest = example.genealogy
  if forest === nothing || isempty(forest)
    return _no_history_data!(panel, title, "There are no dated sequences in this example.", axis)
  end
  history = _as_history(example)
  names = _roster_names(length(history.initial), labels)
  positions = _episode_positions(history)
  ax = _history_axis(panel; title, xlabel="Study time", yreversed=true, ygridvisible=false,
                     subtitle="Diamonds identify samples   ·   Branches trace ancestry", axis)
  sample_labels = String[]
  start, stop = history.window
  for part in forest
    root, tip = _genealogy_rows!(ax, part, names, sample_labels, positions, person, episode)
    start, stop = min(start, root), max(stop, tip)
  end
  ax.yticks = (eachindex(sample_labels), sample_labels)
  margin = 0.03*(stop-start)
  limits!(ax, start-margin, stop+margin, 0.5, length(sample_labels)+0.5)
  _clock!(ax, time)
  return ax
end
Pathogen.genealogyplot(source; options...) = _history_figure(genealogyplot!, source; options...)

function Pathogen.locationplot!(panel, example::SingleHistory;
    population=example isa Simulation ? example.model.population : nothing,
    labels=nothing, x=nothing, y=nothing, person=nothing, episode=1, time=nothing,
    title=nothing, axis=(;))
  history = _as_history(example)
  date = something(time, last(history.window))
  heading = something(title, "Location and state at time $(round(date; digits=3))")
  unavailable() = _no_history_data!(panel, heading, "No roster coordinates supplied.", axis)
  population === nothing && return unavailable()
  records = population.risks
  xcolumn = something(x, hasproperty(records, :x) ? :x : :longitude)
  ycolumn = something(y, hasproperty(records, :y) ? :y : :latitude)
  hasproperty(records, xcolumn) && hasproperty(records, ycolumn) || return unavailable()
  n = length(history.initial)
  nrow(records) == n || throw(DimensionMismatch("Coordinates must cover the original roster"))
  names = _roster_names(n, labels, population)
  known(value) = value isa Real && isfinite(value)
  located = findall(known.(records[!,xcolumn]) .& known.(records[!,ycolumn]))
  isempty(located) && return unavailable()
  subtitle = "$(length(located)) of $n people located"
  if person !== nothing
    episodes = collect(acquisitions(history, person))
    started = episode in eachindex(episodes) && episodes[episode].time <= date
    status = started ? "began at $(episodes[episode].time)" : "absent so far"
    subtitle *= "   ·   $(names[person]), episode $episode $status"
  end
  ax = _history_axis(panel; title=heading, subtitle, xautolimitmargin=(0.15,0.18),
                     yautolimitmargin=(0.20,0.24), xlabel=string(xcolumn), ylabel=string(ycolumn),
                     aspect=DataAspect(), axis)
  midpoint = mean(extrema(records[located, xcolumn]))
  for i in located
    state = state_at(history, i, date)
    xx, yy = records[i,xcolumn], records[i,ycolumn]
    selected = i == person
    scatter!(ax, [xx], [yy]; color=_stage_colour(history.graph, state),
             marker=state in history.graph.infectious ? :diamond : :circle,
             markersize=selected ? 21 : 14, strokewidth=selected ? 2 : 0,
             strokecolor=colour(7), label=history.graph.labels[state])
    if n <= 20 || selected
      right = xx > midpoint
      text!(ax, xx, yy; text="$(names[i]) · $(history.graph.labels[state])",
            offset=(right ? -9 : 9, 7), align=(right ? :right : :left, :bottom), fontsize=12)
    end
  end
  autolimits!(ax)
  return ax
end
Pathogen.locationplot(data; options...) = _history_figure(locationplot!, data; options...)

function Pathogen.transmissionplot!(panel, examples::RealizationSet;
    columns=min(3,length(examples)), labels=examples.result.labels, options...)
  columns > 0 || throw(ArgumentError("Use at least one column"))
  layout = GridLayout(panel)
  axes = Axis[]
  for (k, example) in enumerate(examples)
    position = layout[cld(k,columns),mod1(k,columns)]
    push!(axes, transmissionplot!(position, example; labels, title=_example_heading(example), options...))
  end
  return axes
end
function Pathogen.transmissionplot(examples::RealizationSet;
    columns=min(3,length(examples)), size=(450columns, 290cld(length(examples), columns)), options...)
  canvas = Figure(; size)
  transmissionplot!(canvas[1,1], examples; columns, options...)
  return canvas
end

function _state_key!(panel, graph)
  elements = [LineElement(; color=_stage_colour(graph, state), linewidth=6) for state in graph.states]
  names = [graph.labels[state] for state in graph.states]
  Legend(panel, elements, names; framevisible=false, orientation=:horizontal)
end

function Makie.plot(example::OutbreakRealization; labels=nothing, time=nothing, person=nothing,
    episode=1, size=(990,660), population=nothing)
  canvas = Figure(; size)
  Label(canvas[0,1:2], _example_heading(example); fontsize=19)
  _state_key!(canvas[3,1:2], _as_history(example).graph)
  selection = (; person, episode, time)
  epidemicplot!(canvas[1,1], example; selection...)
  timelineplot!(canvas[1,2], example; labels, selection...)
  transmissionplot!(canvas[2,1], example; labels, selection...)
  if example.genealogy === nothing
    locationplot!(canvas[2,2], example; population, labels, selection...)
  else
    genealogyplot!(canvas[2,2], example; labels, selection...)
  end
  return canvas
end

function Makie.plot(examples::RealizationSet; labels=examples.result.labels, time=nothing,
    person=nothing, episode=1, size=(1040, 270length(examples)+85))
  canvas = Figure(; size)
  Label(canvas[0,1:2], examples.result.label; fontsize=18)
  selection = (; labels, time, person, episode)
  for (i, example) in enumerate(examples)
    timelineplot!(canvas[i,1], example; title=_example_heading(example), selection...)
    transmissionplot!(canvas[i,2], example; title="Origins in the same outbreak", selection...)
  end
  _state_key!(canvas[length(examples)+1,1:2], _as_history(first(examples)).graph)
  Label(canvas[length(examples)+2,1:2],
    "Examples illustrate complete outbreaks. Group probabilities come from the original draws.";
    fontsize=13)
  return canvas
end
