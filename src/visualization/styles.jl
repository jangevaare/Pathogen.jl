# Pair hue with a second cue for print and readers with colour vision
# deficiencies. The slots are presentation choices only. Any graph can
# introduce arbitrary states and override colours by name.
const _plot_colours = ("#1969A5", "#C24A16", "#00796B", "#8444A0",
                       "#836000", "#89688D", "#68783C", "#D43060", "#5C6054")
const _plot_lines = (:dash, :solid, :dot, :dashdot)
const _plot_shapes = (:circle, :utriangle, :rect, :diamond, :cross, :dtriangle,
                      :pentagon, :xcross, :star5, :hexagon)
const _plot_names = (State_S, State_I, State_R, State_E)

function _style_index(names, state)
  slot = findfirst(==(state), _plot_names)
  if slot !== nothing
    state in names && return slot
  else
    # Give additional states the unused colours before cycling the palette.
    i = 0
    for name in names
      name in _plot_names && continue
      i += 1
      while i <= length(_plot_names) && _plot_names[i] in names
        i += 1
      end
      name == state && return i
    end
  end
  throw(ArgumentError("Unknown state $state"))
end

function _style(i)
  return (color=_plot_colours[mod1(i,length(_plot_colours))],
          line=_plot_lines[mod1(i,length(_plot_lines))],
          shape=_plot_shapes[mod1(i,length(_plot_shapes))])
end

_state_style(::Type{S}, state) where S<:DiseaseStateSequence =
  _style(_style_index(convert(Tuple,S),state))
function _state_style(g::DiseaseGraph, state)
  s = _style(_style_index(g.states,state))
  return (color=get(g.colors,state,s.color), line=s.line, shape=s.shape)
end

_state_color(model, state) = _state_style(model,state).color
_state_label(g::DiseaseGraph, state) = g.labels[state]
_state_label(::Type{S}, state) where S<:DiseaseStateSequence = string(state)
