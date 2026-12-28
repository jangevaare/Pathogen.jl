# A panel receives either a space in a layout or an axis that already
# belongs to its caller. Shared axes keep the caller's font and theme.
function _history_axis(panel; axis=(;), options...)
  settings = merge((; options...), axis)
  if panel isa Axis
    for (attribute, value) in pairs(settings)
      setproperty!(panel, attribute, value)
    end
    return panel
  end
  return Axis(panel; settings...)
end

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
  names = [graph.labels[s] * (s in graph.infectious ? " *" : "") for s in states]
  descriptions = String[]
  for (i, edge) in enumerate(rows)
    rate = source isa DiseaseProcess ? source.rates[i] : source.rates[edge.name]
    label = edge.cause === nothing ? (edge.acquisition ? "Acquisition" : "Change of state") :
            string(edge.cause, edge.acquisition ? " acquisition" : "")
    push!(descriptions, "$label  ·  $(_rate_description(rate))")
  end
  ax = _history_axis(panel; title, subtitle="* Infectious state     ● Starting state     ▶ Destination",
    xticks=(eachindex(states), names), yticks=(eachindex(rows), descriptions),
    xaxisposition=:top, yreversed=true, ygridvisible=false, axis)
  limits!(ax, 0.72, length(states)+0.28, max(1, length(rows))+0.6, 0.4)
  for (i, edge) in enumerate(rows)
    left, right = findfirst(==(edge.from), states), findfirst(==(edge.to), states)
    lines!(ax, [left, right], [i, i]; linewidth=2, color=colour(7))
    scatter!(ax, [left], [i]; marker=:circle, markersize=15, color=_stage_colour(graph, edge.from))
    scatter!(ax, [right], [i]; marker=right > left ? :rtriangle : :ltriangle,
             markersize=22, color=_stage_colour(graph, edge.to))
  end
  hidespines!(ax)
  return ax
end

Pathogen.processplot(data; options...) = _history_figure(processplot!, data; options...)

function _marks!(ax, law::VisitSchedule, data)
  for (result, marker, index, label) in ((true, :cross, 2, "Positive"), (false, :hline, 1, "Negative"),
                                         (missing, :xcross, 7, "Missed visit"))
    visits = law.visits[findall(isequal(result), data)]
    isempty(visits) && continue
    scatter!(ax, last.(visits), first.(visits); marker, markersize=15, color=colour(index),
             strokewidth=1.2, strokecolor=colour(index), label)
  end
end

function _marks!(ax, law::DelayedReports, data)
  coverage = Point2d[]
  for (person, intervals) in law.coverage, (left, right) in intervals
    push!(coverage, Point2d(left, person), Point2d(right, person))
  end
  isempty(coverage) || linesegments!(ax, coverage; color=(colour(3), 0.25),
                                     linewidth=6, label="Report coverage")
  isempty(data) || scatter!(ax, [r.time for r in data], [r.individual for r in data];
                            marker=:diamond, markersize=15, color=colour(3), label="Recorded report")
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
  if hasproperty(constraints, :durations)
    for rule in constraints.durations
      bounds = rule.lower == rule.upper ? string(rule.lower) : "$(rule.lower)–$(rule.upper)"
      names[rule.individual] *= "\n$(rule.first) to $(rule.second) in $bounds"
    end
  end
  if hasproperty(constraints, :forbidden)
    for rule in constraints.forbidden
      names[rule.individual] *= "\nNo $(rule.transition) #$(rule.occurrence)"
    end
  end
end

function _evidence_bounds!(ax, problem)
  for rule in problem.constraints
    i = rule.individual
    if rule.lower == rule.upper
      scatter!(ax, [rule.lower], [i+0.21]; marker=:rect, markersize=9, color=colour(1),
               label="Known date")
    else
      lines!(ax, [rule.lower, rule.upper], fill(i+0.21, 2); linewidth=5, color=colour(6),
             label="Allowed date")
    end
  end
  known = problem.evidence.fixed_paths
  if known !== nothing && !isempty(known)
    scatter!(ax, [e.time for e in known], [e.individual+0.21 for e in known];
             marker=:rect, markersize=9, color=colour(1), label="Known date")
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
  for (kind, marker, label) in ((:onset, :utriangle, "Onset reported"),
                                 (:removal, :dtriangle, "Removal reported"))
    reported = filter(d -> d.kind === kind, dates)
    isempty(reported) || scatter!(ax, [d.time for d in reported], [d.person for d in reported];
                                  marker, markersize=14, color=colour(3), label)
  end
  if example !== nothing
    history = _as_history(example)
    history.initial == model.initial && history.window == model.window ||
      throw(ArgumentError("Use a complete history with the same entry states and follow-up."))
    hidden = records isa InferenceProblem ? records.hidden : eachindex(names)
    inferred = [event for event in history if event.individual in hidden]
    isempty(inferred) || scatter!(ax, [e.time for e in inferred], [e.individual-0.3 for e in inferred];
                                  marker=:vline, markersize=13, color=colour(5), label="Inferred event")
  end
  records isa InferenceProblem && _evidence_bounds!(ax, records)
  isempty(samples) || scatter!(ax, sample_dates, [s.individual-0.17 for s in samples];
    marker=:star5, color=colour(4), markersize=13, label="Sequence collected")
  _clock!(ax, time)
  return ax
end
Pathogen.evidenceplot(data; legend=true, options...) =
  _history_figure(evidenceplot!, data; legend, options...)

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
  for (i, initial) in enumerate(history.initial)
    previous, state, number = first(history.window), initial, 0
    for event in events_for(history, i)
      push!(intervals[state], Point2d(previous,i), Point2d(event.time,i))
      edge = transition(graph, event.transition)
      if edge.acquisition
        number += 1
        push!(markers, Point2d(event.time,i))
        push!(numbers, string(number))
        push!(selected, i == person && number == episode)
      end
      previous, state = event.time, edge.to
    end
    push!(intervals[state], Point2d(previous,i), Point2d(last(history.window),i))
  end
  for state in graph.states
    isempty(intervals[state]) && continue
    linesegments!(ax, intervals[state]; linewidth=9, color=_stage_colour(graph, state),
                  label=graph.labels[state])
  end
  if !isempty(markers)
    scatter!(ax, markers; marker=:circle, markersize=19, color=:white,
             strokewidth=ifelse.(selected, 3.0, 1.2), strokecolor=ifelse.(selected, colour(2), colour(7)))
    text!(ax, markers; text=numbers, align=(:center,:center), color=:black, fontsize=11)
  end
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

function _outbreak_distribution!(panel, source, quantity, title, axis, selection)
  label = get(Dict(:people=>"People with a new episode", :episodes=>"New episodes",
                   :first_acquisition=>"First acquisition time", :peak=>"Peak infectious count",
                   :peak_time=>"Time of peak prevalence"), quantity, nothing)
  isnothing(label) && throw(ArgumentError("Unknown outbreak measure $quantity"))
  rows = selected_histories(source; selection...)
  values = [getproperty(outbreak_measures(row.state.history), quantity) for row in rows]
  valid = [i for i in eachindex(rows) if !ismissing(values[i]) && isfinite(rows[i].logweight)]
  # Condition before exponentiating. Even when all the dated histories
  # have log weights below -800, their relative probabilities are known.
  logs = Float64[rows[i].logweight for i in valid]
  peak = maximum(logs; init=-Inf)
  relative = exp.(logs .- peak)
  total = sum(relative)
  logmass = isempty(valid) ? -Inf : peak + log(total)
  subtitle = "Chance of a defined answer   ·   $(_history_probability(logmass))"
  ax = _history_axis(panel; title=something(title, label), subtitle, xlabel=label,
                     ylabel="Cumulative probability when defined", axis)
  if !isempty(valid)
    order = sortperm(values[valid])
    x = Float64.(values[valid[order]])
    y = cumsum(relative[order]) ./ total
    stairs!(ax, [first(x); x], [0.; y]; step=:post, color=colour(1), linewidth=2.2)
  else
    text!(ax, 0.5, 0.5; text="No defined dates", align=(:center,:center), space=:relative)
  end
  ylims!(ax, -0.025, 1.025)
  return ax
end

function Pathogen.epidemicplot!(panel, source::Union{Ensemble,SingleHistory};
    quantity=:prevalence, state=nothing, times=nothing, examples=0, level=0.95, title=nothing,
    time=nothing, person=nothing, episode=1, axis=(;), selection...)
  if !(quantity in (:prevalence, :incidence))
    source isa Ensemble || throw(ArgumentError("Select a fit or a result for an outbreak distribution"))
    return _outbreak_distribution!(panel, source, quantity, title, axis, selection)
  end
  single = source isa SingleHistory
  curve = single ? epidemic_trajectory(_as_history(source); quantity, state, times) :
    epidemic_trajectory(source; quantity, state, times, examples, level, selection...)
  counts = curve.table
  prevalence = quantity === :prevalence
  name = !prevalence ? "New episodes per interval (left, right]" :
         isnothing(state) ? "People infectious" : "People in state $state"
  subtitle = single ? "One complete history" :
    "Posterior mean and $(percentage(level)) pointwise credible band"
  ax = _history_axis(panel; title=something(title, name), subtitle, xlabel="Study time",
                     ylabel=prevalence ? "People" : "Episodes", axis)
  if single
    x, y = _curve_points(counts, counts.count)
    stairs!(ax, x, y; step=:post, color=colour(1), linewidth=2.4)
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
    band!(ax, x, lower, upper; color=(colour(6), 0.25))
    highest = max(maximum(counts.upper), maximum(counts.mean))
    for path in curve.paths
      _, y = _curve_points(counts, path.counts)
      highest = max(highest, maximum(y))
      stairs!(ax, x, y; step=:post, color=(colour(7), 0.26), linewidth=1)
    end
    _, y = _curve_points(counts, counts.mean)
    lines!(ax, x, y; color=colour(1), linewidth=2.4)
  end
  _clock!(ax, time)
  xlims!(ax, first(x), last(x))
  ylims!(ax, 0, max(1.0, 1.1 * highest))
  return ax
end
Pathogen.epidemicplot(data; options...) = _history_figure(epidemicplot!, data; options...)
