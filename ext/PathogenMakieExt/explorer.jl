# All five panels take the same OutbreakRealization. The probability panel
# belongs to the full selection and stays fixed while a reader moves in time.
function Pathogen.explore(source::Union{Ensemble,RealizationSet}; draw=1, time=nothing,
    person=nothing, episode=nothing, labels=nothing, size=(1320, 1190), figure=(;),
    return_controls=false, selection...)
  from_examples = source isa RealizationSet
  result = from_examples ? source.result : source isa PosteriorResult ? source : nothing
  !isempty(selection) && result !== nothing &&
    throw(ArgumentError("The result already identifies the selected histories."))
  # A particle with zero mass cannot represent the fitted outbreak. Very
  # small positive probabilities remain selectable on the log scale.
  rows = from_examples ? source :
         filter(row -> isfinite(row.logweight), selected_histories(source; selection...))
  isempty(rows) && throw(ArgumentError("Select at least one saved history."))
  checkbounds(rows, draw)
  fit = _study_fit(source)
  population = fit.model.population
  history = first(rows).state.history
  roster = eachindex(history.initial)
  question = isnothing(result) ? nothing : result.question
  person = something(person, hasproperty(question, :person) ? question.person : 1)
  episode = something(episode, hasproperty(question, :episode) ? question.episode : 1)
  person isa Integer && person in roster || throw(ArgumentError("Select a person in the study roster."))
  start, stop = history.window
  date = something(time, start)
  start <= date <= stop || throw(ArgumentError("Choose a time within the study."))
  episode isa Integer && episode >= 1 || throw(ArgumentError("Episodes during follow-up start at one."))
  names = isnothing(labels) && !isnothing(result) ? result.labels :
          _roster_names(length(roster), labels, population)

  canvas = Figure(; merge((; size), figure)...)
  heading = Observable("")
  Label(canvas[1,1:2], heading; fontsize=18, tellwidth=false)
  panels = (timeline=_history_axis(canvas[2,1]), epidemic=_history_axis(canvas[2,2]),
            transmission=_history_axis(canvas[3,1]), location=_history_axis(canvas[3,2]),
            genealogy=_history_axis(canvas[4,1]))
  # Build the key from the process so a state keeps its label and colour
  # when an individual history skips that state altogether.
  graph = history.graph
  state_keys = [LineElement(color=_stage_colour(graph, state), linewidth=6) for state in graph.states]
  state_names = [graph.labels[state] for state in graph.states]
  Legend(canvas[6,1:2], state_keys, state_names; orientation=:horizontal, framevisible=false,
         nbanks=cld(length(state_keys), 6), labelsize=14)
  posterior = if isnothing(result)
    epidemicplot!(canvas[4,2], source; selection..., title="All selected histories")
  else
    posteriorplot!(canvas[4,2], result)
  end

  # A short cache makes scrubbing through a date or returning to an
  # adjacent draw cheap, even for a large fit with many dated samples.
  cache = Dict{Int,OutbreakRealization}()
  function outbreak(index)
    from_examples && return rows[index]
    get!(cache, index) do
      length(cache) >= 16 && delete!(cache, first(keys(cache)))
      saved_outbreak(source, rows[index])
    end
  end
  selected = Observable{OutbreakRealization}(outbreak(draw))
  illustration = !isnothing(result) && _illustrative(result) ? "Illustrative histories  ·  " : ""
  function refresh(index, date, individual, occurrence)
    example = outbreak(index)
    selected[] = example
    for panel in panels
      empty!(panel)
      panel.title[] = panel.subtitle[] = ""
      panel.xlabel[] = panel.ylabel[] = ""
    end
    options = (; time=date, person=individual, episode=occurrence)
    present = length(collect(acquisitions(example.state.history, individual))) >= occurrence
    status = present ? "" : " (absent)"
    identity = "$illustration$(_example_heading(example))"
    focus = "$(names[individual]), episode $occurrence$status  ·  time $(round(date; digits=3))"
    heading[] = question_lines(identity, 100) * "\n" * question_lines("$focus  ·  $(_link_description(example))", 100)
    timelineplot!(panels.timeline, example; labels=names, options...)
    epidemicplot!(panels.epidemic, example; options...)
    transmissionplot!(panels.transmission, example; labels=names, options...)
    locationplot!(panels.location, example; population, labels=names, options...)
    genealogyplot!(panels.genealogy, example; labels=names, options...)
    for panel in panels
      reset_limits!(panel)
    end
  end

  counts = zeros(Int, length(roster))
  max_episode = maximum(rows; init=episode) do row
    fill!(counts, 0)
    for event in acquisitions(row.state.history)
      counts[event.individual] += 1
    end
    maximum(counts)
  end
  # Avoid dividing by zero on a slider with a single possible position.
  function control(column, label, values, initial)
    box = GridLayout(figcontrols[1,column])
    value = Observable(initial)
    if length(values) > 1
      slider = Slider(box[2,1]; range=values, startvalue=initial)
      on(slider.value) do v
        v == value[] || (value[] = v)
      end
      on(value) do v
        v == slider.value[] || set_close_to!(slider, v)
      end
    end
    display_value = lift(value) do number
      shown = number isa Integer ? number : round(number; digits=3)
      return "$label  $shown"
    end
    Label(box[1,1], display_value; tellwidth=false)
    return value
  end
  dates = sort!(unique!([collect(range(start,stop;length=201)); Float64(date)]))
  figcontrols = GridLayout()
  canvas[5,1:2] = figcontrols
  current_draw = control(1, "Draw", eachindex(rows), Int(draw))
  current_time = control(2, "Time", dates, Float64(date))
  current_person = control(3, "Person", roster, Int(person))
  current_episode = control(4, "Episode", 1:max_episode, Int(episode))
  onany(refresh, current_draw, current_time, current_person, current_episode)
  refresh(draw, date, person, episode)
  controls = (draw=current_draw, time=current_time, person=current_person, episode=current_episode)
  return return_controls ? (; figure=canvas, selected, controls, panels, posterior, heading) : canvas
end
