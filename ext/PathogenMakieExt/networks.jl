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
  basis = example.basis === :conditional_links ? "conditional links" :
          example.basis === :saved_outcomes ? "saved outcomes" : "answer availability"
  return "$date\n$(example.stratum) group $(_history_probability(example.log_probability)) ($basis)"
end

function _no_history_data!(panel, title, message, axis)
  ax = _history_axis(panel; title, axis)
  hidedecorations!(ax)
  hidespines!(ax)
  text!(ax, 0.5, 0.5; space=:relative, align=(:center,:center), text=message, fontsize=13)
  return ax
end

function _source_arrow!(ax, x1, y1, x2, y2, color)
  # A direct link across several rows can look like a chain through an
  # intervening episode. Bend its first half, meeting the straight shaft
  # tangentially. Endpoints stay at the sampled acquisition dates.
  across = abs(y2-y1) > 1 && x2 != x1
  if across
    t = range(0.,0.5;length=16)
    x = @. x1 + (x2-x1)*t
    y = @. y1 + (y2-y1)*(4/3)*t^2
    lines!(ax,x,y; color,linewidth=1.8)
    x1,y1 = last(x),last(y)
  end
  # Leave room for the child's marker after the arrowhead.
  fraction = across ? 0.72 : 0.82
  dx, dy = fraction*(x2-x1), fraction*(y2-y1)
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
  provenance = source isa OutbreakRealization ? _link_description(source) :
               source isa Simulation ? "Simulated sources" : "Assigned sources"
  subtitle = "$provenance   ·   E = entry episode"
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
function Pathogen.transmissionplot!(panel, source::Ensemble; episode=nothing, estimator=nothing,
    labels=nothing, title=nothing, axis=(;), selection...)
  probabilities = transmission_probabilities(source; episode, estimator, selection...)
  firstrow = first(probabilities)
  heading = something(title,"Possible sources of episode $(firstrow.episode)")
  subtitle = "$(firstrow.estimator) estimator   ·   Grey = undefined"
  firstrow.episode_override && (subtitle *= "   ·   episode override")
  firstrow.estimator_override && (subtitle *= "   ·   estimator override")
  source isa PosteriorResult && _illustrative(source) && (subtitle *= "   ·   illustrative histories")
  population = _observations(source).model.population
  n = nrow(population.risks)
  names = _roster_names(n, labels, population)
  values = fill(NaN, n+1, n)
  recipients = copy(names)
  for row in eachrow(probabilities)
    recipients[row.recipient] = "$(names[row.recipient])  $(_history_probability(row.log_occurrence))"
    values[row.source+1,row.recipient] = coalesce(row.probability, NaN)
  end
  # Thin the ticks on a large roster, keeping the requested pair visible.
  stride = cld(n,12)
  people = collect(1:stride:n)
  if source isa PosteriorResult && source.question isa InfectedBy
    q = source.question
    push!(people,q.person)
    q.other == 0 || push!(people,q.other)
    sort!(unique!(people))
  end
  sources = ["Outside";names[people]]
  ax = _history_axis(panel; title=heading, xlabel="Source, given the episode occurred",
    ylabel="Recipient and probability of episode", yticks=(people, recipients[people]),
    xticks=([1;people .+ 1],sources), yreversed=true, axis,
    xticklabelrotation=n > 6 || maximum(length,sources) > 10 ? pi/3 : 0.,
    subtitle=question_lines(subtitle,62))
  heatmap!(ax, 1:n+1, 1:n, values; colorrange=(0,1), colormap=[:white, colour(1)], nan_color=:lightgrey)
  if n <= 12
    for row in eachrow(probabilities)
      # A tiny positive weight can round to zero. Reserve 0% for a
      # source with no posterior mass and a dash for an absent episode.
      i, j = row.source + 1, row.recipient
      v = values[i,j]
      label = isnan(v) ? "—" : isfinite(row.log_joint_probability) && v < 0.0005 ?
              "<0.05%" : percentage(v)
      text!(ax, i, j; text=label, align=(:center,:center),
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

# Name the actual parent in this draw. The group probability may describe
# several possible parents if selection asked for any alternative source.
function _explanation(example,question,labels)
  question isa InfectedBy || return _example_heading(example)
  history = _as_history(example)
  events = collect(acquisitions(history,question.person))
  question.episode > length(events) && return _absence(question.episode)
  isnothing(example.links) && return "No assigned source"
  child = EpisodeID(question.person,events[question.episode].id)
  link = only(link for link in example.links if link.child == child)
  origin = isnothing(link.source) ? "Outside" : labels[link.source.individual]
  return "$origin → $(labels[question.person]) · episode $(question.episode)"
end

function Pathogen.transmissionplot!(panel, examples::RealizationSet;
    columns=min(3,length(examples)), labels=examples.result.labels, options...)
  columns > 0 || throw(ArgumentError("Use at least one column"))
  layout = GridLayout(panel)
  axes = Axis[]
  for (k, example) in enumerate(examples)
    position = layout[cld(k,columns),mod1(k,columns)]
    heading = _explanation(example,examples.result.question,labels)
    push!(axes, transmissionplot!(position, example; labels, title=question_lines(heading,35), options...))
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
  Legend(panel, elements, names; framevisible=false, orientation=:horizontal, tellwidth=false)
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
    person=nothing, episode=nothing, columns=min(3,length(examples)), size=nothing)
  columns > 0 || throw(ArgumentError("Use at least one column"))
  result = examples.result
  q = result.question
  if q isa Union{InfectedBy,InfectionDate}
    person = something(person,q.person)
    episode = something(episode,q.episode)
  end
  selection = (; labels, time, person, episode=something(episode,1))
  groups = cld(length(examples),columns)
  canvas = Figure(;size=something(size,(410columns,640groups+130)))
  title = _illustrative(result) ? "$(result.label)  ·  illustrative histories" : result.label
  Label(canvas[0,1:columns],question_lines(title,36columns);fontsize=18,tellwidth=false)
  for (i,example) in enumerate(examples)
    row, column = 3cld(i,columns)-2, mod1(i,columns)
    heading = q isa InfectedBy ? _explanation(example,q,labels) : "Example $i"
    Label(canvas[row,column],question_lines(heading,33);font=:bold,fontsize=16,tellwidth=false)
    timelineplot!(canvas[row+1,column],example;title="Disease history",
                  axis=(subtitle=_example_heading(example),),selection...)
    transmissionplot!(canvas[row+2,column],example;title="Transmission links",selection...)
  end
  _state_key!(canvas[3groups+1,1:columns],_as_history(first(examples)).graph)
  Label(canvas[3groups+2,1:columns],
    question_lines("Group probabilities describe the selection rule. Panel counts do not estimate probabilities.",46columns);
    fontsize=13,tellwidth=false)
  return canvas
end
