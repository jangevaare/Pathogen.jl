# Keep each state in one series, using NaN to separate disjoint spells.
# The vertical line runs from the source's row to the new acquisition.
_plot_points() = (Float64[], Float64[])
function _segment!(path, x1, y1, x2, y2)
  append!(path[1], (x1, x2, NaN))
  append!(path[2], (y1, y2, NaN))
end

function _timeline(h, people, links)
  isempty(people) && throw(ArgumentError("Select one or more people"))
  eltype(people) <: Bool && throw(ArgumentError("Select people by roster index"))
  rows = Dict(i => j for (j,i) in enumerate(people))
  length(people) == length(rows) || throw(ArgumentError("Select each person once"))
  parents = links === nothing ? nothing : _episode_parents(h, links)
  spells = Dict(state => _plot_points() for state in h.graph.states)
  edges = _plot_points()
  markers = Dict(k => _plot_points() for k in (:acquired, :outside, :source, :other))

  for (row, i) in enumerate(people)
    state, start = h.initial[i], first(h.window)
    for e in events_for(h, i)
      start < e.time && _segment!(spells[state], start, row, e.time, row)
      edge = transition(h.graph, e.transition)
      if edge.acquisition
        key = :acquired
        if parents !== nothing
          parent = parents[EpisodeID(i, e.id)]
          if parent === nothing
            key = :outside
          elseif haskey(rows, parent.individual)
            from = rows[parent.individual]
            _segment!(edges, e.time, from, e.time, row)
            push!(markers[:source][1], e.time)
            push!(markers[:source][2], from)
          else
            key = :other
          end
        end
        push!(markers[key][1], e.time)
        push!(markers[key][2], row)
      end
      state, start = edge.to, e.time
    end
    start < last(h.window) && _segment!(spells[state], start, row, last(h.window), row)
  end
  return spells, edges, markers
end

@recipe function f(h::History, links::AbstractVector{Transmission})
  transmissions := links
  h, 1:length(h.initial)
end

@recipe function f(h::History, people::AbstractVector{<:Integer};
                   transmissions=nothing, linkcolor=:black, sourcefill=:white)
  spells, edges, markers = _timeline(h, people, transmissions)
  xguide --> "Time"
  yguide --> "Person"
  yflip --> true
  yticks --> (collect(1:length(people)), string.(people))
  ylims --> (0.5, length(people)+0.5)
  ygrid --> false
  legend --> :outerright
  for state in h.graph.states
    isempty(spells[state][1]) && continue
    style = _state_style(h.graph, state)
    @series begin
      linecolor --> style.color
      linestyle --> style.line
      linewidth --> 3.5
      label --> h.graph.labels[state]
      seriestype := :path
      spells[state]
    end
  end
  if !isempty(edges[1])
    @series begin
      linecolor --> linkcolor
      label := ""
      linewidth --> 1.5
      seriestype := :path
      edges
    end
  end
  for (key, name, shape) in ((:source,"Source",:circle), (:acquired,"Acquisition",:circle),
                             (:outside,"External source",:diamond), (:other,"Source off plot",:utriangle))
    isempty(markers[key][1]) && continue
    @series begin
      label --> name
      markercolor --> (key === :source ? sourcefill : linkcolor)
      markerstrokecolor --> linkcolor
      markershape --> shape
      # Under the course tie rule a recipient may transmit at the same
      # instant. Keep the larger source ring visible behind the recipient.
      markersize --> (key === :source ? 6 : 4)
      seriestype := :scatter
      markers[key]
    end
  end
end
