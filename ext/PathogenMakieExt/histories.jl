# A panel receives either a space in a layout or an axis that already
# belongs to its caller. Shared axes keep the caller's font and theme.
_history_axis(panel; axis=(;), options...) = _plot_axis(panel, (; options...); axis)

function _history_figure(draw!, source; size=(760, 390), figure=(;), legend=false, options...)
  canvas = Figure(; merge((; size), figure)...)
  panel = draw!(canvas[1,1], source; options...)
  if legend
    Legend(canvas[2,1], panel; orientation=:horizontal, framevisible=false, merge=true,
           unique=true, labelsize=13)
  end
  return canvas
end

const SingleHistory = Union{History, EpidemicState, HistoryDraw, OutbreakRealization, Simulation}
const Ensemble = Union{MCMC, TemperedMCMC, ParticleFit, PosteriorResult}

_as_history(history::History) = history
_as_history(state::EpidemicState) = state.history
_as_history(example) = example.state.history
_observations(data::Union{HistoryObservations, InferenceProblem}) = data
_observations(fit::MCMC) = fit.problem
_observations(fit::TemperedMCMC) = _observations(fit.cold)
_observations(source::Union{ParticleFit, PosteriorResult}) = _observations(source.fit)

function _roster_names(n, labels, population=nothing)
  if labels === nothing && population !== nothing
    records = population.risks
    labels = hasproperty(records, :name) ? records.name : hasproperty(records, :id) ? records.id : nothing
  end
  labels === nothing && return string.(1:n)
  length(labels) == n || throw(DimensionMismatch("Supply one name for each person on the roster"))
  names = [ismissing(value) ? "Person $i" : string(value) for (i, value) in enumerate(labels)]
  return allunique(names) ? names : ["$name (row $i)" for (i, name) in enumerate(names)]
end

_stage_colour(graph, state) = get(graph.colors, state, colour(findfirst(==(state), graph.states)))
function _clock!(panel, time)
  time === nothing || vlines!(panel, [time]; color=colour(7), linestyle=:dash, linewidth=1.7)
end

function _roster_axis(panel, names, window; person=nothing, axis=(;), options...)
  n = length(names)
  person === nothing || person in 1:n || throw(ArgumentError("Select a person in 1:$n"))
  ax = _history_axis(panel; xlabel="Study time", yticks=(1:n, names), yreversed=true,
                     ygridvisible=false, axis, options...)
  padding = 0.035 * (last(window) - first(window))
  limits!(ax, first(window)-padding, last(window)+padding, n+0.5, 0.5)
  person === nothing || hspan!(ax, person-0.42, person+0.42; color=(colour(5), 0.15))
  return ax
end

# A row for each route keeps parallel causes and reverse transitions
# distinguishable. State positions stay fixed across all rows.
_rate_description(rate::Acquisition) = _rate_description(rate.rate)
_rate_description(rate::Real) = string(rate, " per time unit")
_rate_description(rate::SourceRates) = "outside + infectious sources"
_rate_description(rate::AbstractVector) = "individual rates"
_rate_description(rate) = "calculated rate"

function Pathogen.processplot!(panel, source::Union{DiseaseProcess,EpidemicModel};
                               title="How can the disease progress?", axis=(;))
  graph = source isa DiseaseProcess ? source : source.graph
  states = graph.states
  rows = graph.transitions
  names = [graph.labels[s] * (s in graph.infectious ? "\n(infectious)" : "") for s in states]
  descriptions = String[]
  for (i, edge) in enumerate(rows)
    rate = source isa DiseaseProcess ? source.rates[i] : source.rates[edge.name]
    label = edge.cause === nothing ? (edge.acquisition ? "Acquisition" : "Change of state") :
            string(edge.cause, edge.acquisition ? " acquisition" : "")
    push!(descriptions, "$label  ·  $(_rate_description(rate))")
  end
  ax = _history_axis(panel; title, subtitle="Open circle at the start    ·    Filled circle at the destination",
    xticks=(eachindex(states), names), yticks=(eachindex(rows), descriptions),
    xaxisposition=:top, yreversed=true, ygridvisible=false, axis)
  limits!(ax, 0.72, length(states)+0.28, max(1, length(rows))+0.6, 0.4)
  for (i, edge) in enumerate(rows)
    left, right = findfirst(==(edge.from), states), findfirst(==(edge.to), states)
    lines!(ax, [left, right], [i, i]; linewidth=2, color=colour(7))
    _circles!(ax, [left], [i]; markersize=14, color=:white, strokewidth=2.5,
              strokecolor=_stage_colour(graph, edge.from))
    _circles!(ax, [right], [i]; markersize=18, color=_stage_colour(graph, edge.to))
  end
  hidespines!(ax)
  return ax
end

Pathogen.processplot(data; options...) = _history_figure(processplot!, data; options...)

# Use the same key on a bare timeline and on top of a probability heatmap.
function _visit_points!(ax, visits, status)
  if ismissing(status)
    return _circles!(ax, visits; label="Missed visit", markersize=8, color=colour(7),
                     strokecolor=:white, strokewidth=1.5)
  end
  return _circles!(ax, visits; label=status ? "Positive" : "Negative", markersize=13,
                   color=status ? colour(2) : :white,
                   strokecolor=status ? :black : colour(1), strokewidth=2)
end

function _marks!(ax, law::VisitSchedule, data)
  for status in (true, false, missing)
    visits = [Point2d(t, i) for ((i,t), value) in zip(law.visits, data) if isequal(value, status)]
    isempty(visits) || _visit_points!(ax, visits, status)
  end
end

function _marks!(ax, law::DelayedReports, data)
  coverage = Point2d[]
  for (person, intervals) in law.coverage, (left, right) in intervals
    push!(coverage, Point2d(left, person), Point2d(right, person))
  end
  isempty(coverage) || linesegments!(ax, coverage; color=(colour(3), 0.25),
                                     linewidth=6, label="Report coverage")
  isempty(data) || _circles!(ax, [r.time for r in data], [r.individual for r in data];
                            markersize=15, color=colour(3), label="Recorded report")
end
function _marks!(ax, law::IndependentObservations, data)
  for (channel, values) in zip(law.laws, data)
    _marks!(ax, channel, values)
  end
end
_marks!(ax, law::Nothing, data) = nothing
function _marks!(ax, law, data)
  text!(ax, 0.5, 0.95; text="Custom observations have no date display", space=:relative,
        align=(:center,:top), fontsize=12)
end

# A duration is a relation between two dates. Drawing each projected
# window by itself would hide that relation, so keep it in the row label.
function _bound_labels!(names, problem)
  constraints = problem.constraints
  fixed = problem.evidence.fixed_paths
  if fixed !== nothing
    for i in setdiff(eachindex(names), problem.hidden)
      isempty(events_for(fixed,i)) && (names[i] *= "\nKnown to have no events")
    end
  end
  if !isnothing(constraints.unordered)
    for i in constraints.unordered.people
      names[i] *= "\nCase, date unassigned"
    end
  end
  for rule in constraints.durations
    bounds = rule.lower == rule.upper ? string(rule.lower) : "$(rule.lower)–$(rule.upper)"
    names[rule.individual] *= "\n$(rule.first) to $(rule.second) in $bounds"
  end
  for rule in constraints.forbidden
    names[rule.individual] *= "\nNo $(rule.transition) #$(rule.occurrence)"
  end
end

function _evidence_bounds!(ax, problem)
  # The acquisition dates are known as a group. Connecting their extremes
  # would suggest that any date in between could be assigned to a case.
  cases = problem.constraints.unordered
  if !isnothing(cases)
    vlines!(ax, cases.dates; linestyle=:dash, color=colour(1), label="Dates awaiting assignment")
    return
  end
  for rule in problem.constraints.windows
    i = rule.individual
    if rule.lower == rule.upper
      _circles!(ax, [rule.lower], [i+0.21]; markersize=9, color=colour(1),
               label="Known date")
    else
      lines!(ax, [rule.lower, rule.upper], fill(i+0.21, 2); linewidth=5, color=colour(6),
             label="Allowed date")
    end
  end
  known = problem.evidence.fixed_paths
  if known !== nothing && !isempty(known)
    _circles!(ax, [e.time for e in known], [e.individual+0.21 for e in known];
             markersize=9, color=colour(1), label="Known date")
  end
end

function _reported_dates(records)
  reports = hasproperty(records, :case_reports) ? records.case_reports : nothing
  dates = NamedTuple{(:person,:time,:kind),Tuple{Int,Float64,Symbol}}[]
  reports === nothing && return dates
  for (kind, column) in ((:onset, reports.onsets), (:removal, reports.removals))
    column === nothing && continue
    for (person, date) in enumerate(column)
      date isa Real && push!(dates, (; person, time=Float64(date), kind))
    end
  end
  return dates
end

function Pathogen.evidenceplot!(panel, source; labels=nothing, person=nothing, time=nothing,
                                example=nothing,
                                title="Which observations are available?", axis=(;))
  records = _observations(source)
  model = records.model
  names = _roster_names(length(model.initial), labels, model.population)
  records isa InferenceProblem && _bound_labels!(names, records)
  # Reports can arrive after follow-up. Keep the follow-up lines at
  # their original length even when the calendar needs to extend further.
  dates = _reported_dates(records)
  samples = isnothing(model.genetics) ? () : model.genetics.samples
  sample_dates = [isfinite(s.time) ? s.time : first(model.window) for s in samples]
  # A dated sequence can be a later report from the person's only
  # episode, even when there is no separate CaseReports record.
  calendar = extrema([model.window...; [d.time for d in dates]; sample_dates])
  ax = _roster_axis(panel, names, calendar; person, title, axis)
  followup = [Point2d(date, i) for i in eachindex(names) for date in model.window]
  linesegments!(ax, followup; color=(colour(7), 0.35), linewidth=1.5, label="Follow-up")
  _marks!(ax, records.law, records.data)
  for (kind, label) in ((:onset, "Onset reported"), (:removal, "Removal reported"))
    reported = filter(d -> d.kind === kind, dates)
    isempty(reported) || _circles!(ax, [d.time for d in reported], [d.person for d in reported];
                                  markersize=13, label, color=kind === :onset ? colour(3) : :white,
                                  strokecolor=colour(2), strokewidth=kind === :onset ? 0 : 2)
  end
  if example !== nothing
    history = _as_history(example)
    history.initial == model.initial && history.window == model.window ||
      throw(ArgumentError("Use a complete history with the same entry states and follow-up."))
    hidden = records isa InferenceProblem ? records.hidden : eachindex(names)
    inferred = [event for event in history if event.individual in hidden]
    isempty(inferred) || _circles!(ax, [e.time for e in inferred], [e.individual-0.3 for e in inferred];
                                  markersize=13, color=colour(5), label="Inferred event")
  end
  records isa InferenceProblem && _evidence_bounds!(ax, records)
  isempty(samples) || _circles!(ax, sample_dates, [s.individual-0.17 for s in samples];
    color=colour(4), markersize=13, label="Sequence collected")
  _clock!(ax, time)
  return ax
end
Pathogen.evidenceplot(data; legend=true, options...) =
  _history_figure(evidenceplot!, data; legend, options...)

# Draw the same intervals in a roster or across several possible paths
# for one person. Only an acquisition starts a new numbered episode.
function _state_intervals(draw, history, person)
  state = history.initial[person]
  had_episode = state in history.graph.episode_states
  previous, number = first(history.window), 0
  for event in events_for(history, person)
    edge = transition(history.graph, event.transition)
    edge.acquisition && (number += 1)
    draw(previous, event.time, state, had_episode, edge.acquisition ? number : nothing)
    had_episode |= edge.acquisition
    previous, state = event.time, edge.to
  end
  draw(previous, last(history.window), state, had_episode, nothing)
end

function _episode_numbers!(ax, markers, numbers, selected=falses(length(markers)))
  isempty(markers) && return
  _circles!(ax, markers; markersize=19, color=:white,
           strokewidth=ifelse.(selected, 3.0, 1.2), strokecolor=ifelse.(selected, colour(2), colour(7)))
  text!(ax, markers; text=numbers, align=(:center,:center), color=:black, fontsize=11)
end

# An acquisition is marked even when several adjacent stages belong to a
# single episode. This distinguishes reinfection from progression.
function Pathogen.timelineplot!(panel, example::SingleHistory; labels=nothing, person=nothing,
                                episode=1, time=nothing, title="When did each state occur?", axis=(;))
  history = _as_history(example)
  graph = history.graph
  population = example isa Simulation ? example.model.population : nothing
  names = _roster_names(length(history.initial), labels, population)
  subtitle = example isa OutbreakRealization ? "One inferred history   ·   Numbers count new episodes" :
             "Numbers count new episodes during follow-up"
  ax = _roster_axis(panel, names, history.window; title, subtitle, person, axis)
  # Group intervals by state. A long outbreak still needs only one
  # line layer per state and one symbol layer for all episode numbers.
  intervals = Dict(state => Point2d[] for state in graph.states)
  markers = Point2d[]
  numbers = String[]
  selected = Bool[]
  for i in eachindex(history.initial)
    _state_intervals(history, i) do start, stop, state, had_episode, next_episode
      push!(intervals[state], Point2d(start,i), Point2d(stop,i))
      if !isnothing(next_episode)
        push!(markers, Point2d(stop,i))
        push!(numbers, string(next_episode))
        push!(selected, i == person && next_episode == episode)
      end
    end
  end
  for state in graph.states
    isempty(intervals[state]) && continue
    linesegments!(ax, intervals[state]; linewidth=9, color=_stage_colour(graph, state),
                  label=graph.labels[state])
  end
  _episode_numbers!(ax, markers, numbers, selected)
  _clock!(ax, time)
  return ax
end
Pathogen.timelineplot(data; legend=true, options...) =
  _history_figure(timelineplot!, data; legend, options...)

# For incidence, keep every interval at its true width. Horizontal segments
# extend across (left, right], including intervals with no new episodes.
function _curve_points(table, values)
  hasproperty(table, :time) && return table.time, values
  return vec(permutedims(hcat(table.left, table.right))), repeat(values; inner=2)
end

# The band and mean use a shared time grid. For a complete history we
# also know the exact times of the jumps between those grid points.
function _example_curves(curve, times)
  paths = NamedTuple[]
  for path in curve.paths
    if curve.quantity === :prevalence && isnothing(times)
      counts = epidemic_trajectory(path.history; state=curve.state).table
      # Changes that leave the count unchanged do not distinguish two curves.
      changes = [true; diff(counts.count) .!= 0]
      changes[end] = true
      x, y = counts.time[changes], counts.count[changes]
    else
      x, y = _curve_points(curve.table, path.counts)
    end
    position = findfirst(p -> p.x == x && p.y == y, paths)
    if isnothing(position)
      push!(paths, (; x, y, number=1))
    else
      paths[position] = (; x, y, number=paths[position].number+1)
    end
  end
  return paths
end

function _epidemic_marks!(ax, x, y, points; color, linewidth, linestyle=:solid)
  if points
    if linestyle === :solid
      _circles!(ax, x, y; color, markersize=9)
    else
      _circles!(ax, x, y; color=:transparent, strokecolor=color, strokewidth=2, markersize=14)
    end
  else
    stairs!(ax, x, y; color, linewidth, linestyle, step=:post)
  end
end

function Pathogen.epidemicplot!(panel, source::Union{Ensemble,SingleHistory};
    quantity=:prevalence, state=nothing, times=nothing, style=:auto, examples=0, rng=nothing, level=0.95,
    title=nothing, time=nothing, person=nothing, episode=1, axis=(;), selection...)
  source isa PosteriorResult && !isempty(selection) &&
    throw(ArgumentError("The result already identifies the selected histories."))
  style in (:auto, :distribution, :interval) ||
    throw(ArgumentError("Choose :distribution or :interval for posterior count curves."))
  if !(quantity in (:prevalence, :incidence))
    style === :auto || throw(ArgumentError("Set style for prevalence or incidence only."))
    source isa Ensemble || throw(ArgumentError("Select a fit or a result for an outbreak distribution"))
    result = outbreak_distribution(source, quantity; level, selection...)
    ax = _history_axis(panel; axis)
    return posteriorplot!(ax, result; title=something(title,result.label)).axis
  end
  single = source isa SingleHistory
  single && style !== :auto &&
    throw(ArgumentError("Choose a fit or posterior result to display uncertainty."))
  distribution = style === :distribution || (!single && style === :auto && examples == 0)
  distribution && examples != 0 &&
    throw(ArgumentError("Use style=:interval to overlay example paths."))
  curve = single ? epidemic_trajectory(_as_history(source); quantity, state, times) :
    epidemic_trajectory(source; quantity, state, times, distribution, examples, rng, level, selection...)
  counts = curve.table
  prevalence = quantity === :prevalence
  points = prevalence && !isnothing(times) && length(times) <= 12
  name = !prevalence ? "New episodes per interval (left, right]" :
         isnothing(state) ? "People infectious" : "People in state $state"
  if single
    subtitle = "One complete history"
  else
    sample = source isa PosteriorResult && _illustrative(source) ?
             "Illustrative histories" : "Posterior"
    if distribution
      return _count_probabilities!(panel, curve; title=something(title,name), time, axis, sample)
    end
    paths = _example_curves(curve, times)
    mean_mark = points ? "Filled circles show" : "Solid line shows"
    subtitle = "$sample  ·  $(percentage(level)) pointwise interval"
    subtitle *= "\n$mean_mark the mean"
    if !isempty(paths)
      symbol = points ? "open circles" : "broken lines"
      subtitle *= "  ·  $symbol show examples"
      subtitle *= "\n$(length(curve.paths)) examples  ·  $(length(paths)) distinct curves"
    end
  end
  ax = _history_axis(panel; title=something(title, name), subtitle, xlabel="Study time",
                     ylabel=prevalence ? "People" : "Episodes", axis)
  if single
    x, y = _curve_points(counts, counts.count)
    _epidemic_marks!(ax, x, y, points; color=colour(1), linewidth=2.4)
    if person !== nothing
      episodes = collect(acquisitions(_as_history(source), person))
      if episode in eachindex(episodes)
        vlines!(ax, [episodes[episode].time]; color=colour(2), linestyle=:dot,
                linewidth=2, label="Selected acquisition")
      end
    end
    highest = maximum(y)
  else
    x, lower = _curve_points(counts, counts.lower)
    _, upper = _curve_points(counts, counts.upper)
    if points
      rangebars!(ax, x, lower, upper; color=colour(6), linewidth=3, whiskerwidth=12)
    else
      band!(ax, x, lower, upper; color=(colour(6), 0.25))
    end
    highest = max(maximum(counts.upper), maximum(counts.mean))
    _, mean = _curve_points(counts, counts.mean)
    _epidemic_marks!(ax, x, mean, points; color=colour(1), linewidth=2.8)
    for (i, path) in enumerate(paths)
      highest = max(highest, maximum(path.y))
      _epidemic_marks!(ax, path.x, path.y, points; color=(colour(2), 0.8), linewidth=1.6,
                       linestyle=isodd(i) ? :dash : :dot)
    end
  end
  _clock!(ax, time)
  padding = points ? 0.04 * (last(x) - first(x)) : 0.
  xlims!(ax, first(x)-padding, last(x)+padding)
  ylims!(ax, -0.05 * max(1,highest), max(1.0, 1.1 * highest))
  return ax
end
Pathogen.epidemicplot(data; options...) = _history_figure(epidemicplot!, data; options...)
