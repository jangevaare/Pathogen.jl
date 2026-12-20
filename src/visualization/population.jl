function _population(pop::Population, ids)
  x = Float64[]
  y = Float64[]
  for i in ids
    push!(x, pop.risks[i, :x])
    push!(y, pop.risks[i, :y])
  end
  return x, y
end

function _ids_by_state(events::Events{T}, state::DiseaseState, time::Real) where T
  state in T || throw(ArgumentError("Invalid state specified"))
  return findall(i -> state_at(events, i, time) == state, 1:individuals(events))
end

function _coordinate_limits(values)
  a, b = extrema(values)
  margin = a == b ? 0.5 : 0.05*(b-a)
  return (a-margin, b+margin)
end

@recipe function f(pop::Population)
  xguide --> ""
  yguide --> ""
  legend --> :none
  xlims --> _coordinate_limits(pop.risks[!, :x])
  ylims --> _coordinate_limits(pop.risks[!, :y])
  aspect_ratio := :equal
  seriestype := :scatter
  markerstrokecolor --> :black
  markercolor --> :black
  markersize --> 2.75
  axis --> nothing
  titlefontcolor --> :black
  framestyle --> :none
  _population(pop, 1:individuals(pop))
end


_plot_course(::Events{S}) where S = (S, convert(Tuple, S))
_plot_course(h::History) = (h.graph, h.graph.states)
_plot_people(e::Events) = individuals(e)
_plot_people(h::History) = length(h.initial)

@recipe function f(pop::Population, events::Union{Events, History}, time::Real)
  n = individuals(pop)
  n == _plot_people(events) || throw(DimensionMismatch("Population and history sizes differ"))
  course, states = _plot_course(events)
  at_time = [state_at(events, i, time) for i in 1:n]
  xguide --> ""
  yguide --> ""
  legend --> :outerright
  xlims --> _coordinate_limits(pop.risks[!, :x])
  ylims --> _coordinate_limits(pop.risks[!, :y])
  aspect_ratio := :equal
  markerstrokecolor --> :black
  markerstrokewidth --> 0.5
  markersize --> 4
  axis --> nothing
  framestyle --> :none
  seriestype := :scatter
  for s in states
    style = _state_style(course, s)
    @series begin
      label --> _state_label(course, s)
      markercolor --> get(plotattributes, :seriescolor, style.color)
      markershape --> style.shape
      _population(pop, findall(==(s), at_time))
    end
  end
end
