# All five panels take the same OutbreakRealization. The probability panel
# belongs to the full selection and stays fixed while a reader moves in time.
_explorer_fit(source::MCMC) = source
_explorer_fit(source::TemperedMCMC) = source.cold
_explorer_fit(source::ParticleFit) = source.fit
_explorer_fit(result::PosteriorResult) = _explorer_fit(result.fit)
_explorer_fit(examples::RealizationSet) = _explorer_fit(examples.result.fit)

function Pathogen.explore(source::Union{Ensemble,RealizationSet}; draw=1, time=nothing,
    person=1, episode=1, labels=nothing, size=(1320, 1040), figure=(;),
    return_controls=false, selection...)
  from_examples = source isa RealizationSet
  result = from_examples ? source.result : source isa PosteriorResult ? source : nothing
  !isempty(selection) && result !== nothing &&
    throw(ArgumentError("The result already identifies the selected histories."))
  rows = from_examples ? source : selected_histories(source; selection...)
  isempty(rows) && throw(ArgumentError("Select at least one saved history."))
  checkbounds(rows, draw)
  fit = _explorer_fit(source)
  population = fit.model.population
  history = first(rows).state.history
  roster = eachindex(history.initial)
  person in roster || throw(ArgumentError("Select a person in the study roster."))
  start, stop = history.window
  date = something(time, start)
  start <= date <= stop || throw(ArgumentError("Choose a time within the study."))
  episode >= 1 || throw(ArgumentError("Episodes during follow-up start at one."))
  names = isnothing(labels) && !isnothing(result) ? result.labels :
          _roster_names(length(roster), labels, population)

  canvas = Figure(; merge((; size), figure)...)
  heading = Observable("")
  Label(canvas[1,1:2], heading; fontsize=21, tellwidth=false)
  panels = (timeline=Axis(canvas[2,1]), epidemic=Axis(canvas[2,2]),
            transmission=Axis(canvas[3,1]), location=Axis(canvas[3,2]),
            genealogy=Axis(canvas[4,1]))
  if isnothing(result)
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
  function refresh(index, date, individual, occurrence)
    example = outbreak(index)
    selected[] = example
    for panel in panels
      empty!(panel)
    end
    options = (; time=date, person=individual, episode=occurrence)
    heading[] = "$(_example_heading(example))    ·    $(names[individual]), episode $occurrence    ·    time $(round(date; digits=3))"
    timelineplot!(panels.timeline, example; labels=names, options...)
    epidemicplot!(panels.epidemic, example; options...)
    transmissionplot!(panels.transmission, example; labels=names, options...)
    locationplot!(panels.location, example; population, labels=names, options...)
    genealogyplot!(panels.genealogy, example; labels=names, options...)
    for panel in panels
      reset_limits!(panel)
    end
  end

  max_episode = maximum(rows; init=episode) do row
    counts = zeros(Int, length(roster))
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
      on(v -> (value[] = v), slider.value)
    end
    Label(box[1,1], lift(v -> "$label  $(round(v; digits=3))", value); tellwidth=false)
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
  return return_controls ? (; figure=canvas, selected, controls, panels) : canvas
end
