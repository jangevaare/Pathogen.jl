"""
    HistoryDraw(state::EpidemicState, components)

The scientific state and its unweighted log contributions. For a supported
state, obtain the contributions from
`logtarget(problem, state; components=true).components`. Treat saved draws
as read-only. Use `logtarget(target, draw.components)` for a different
genetic weight. `draw.history`, `draw.parameters` and `draw.sources`
give direct access to the corresponding parts of `draw.state`.
"""
struct HistoryDraw{P,Z,H}
  state::EpidemicState{H,Z,P}
  components::HistoryScore
end
HistoryDraw(h, p, links, score::HistoryScore) = HistoryDraw(EpidemicState(h, links, p), score)
_stored_history(d::HistoryDraw) = _stored_history(d.state)
_stored_links(d::HistoryDraw) = _stored_links(d.state)

function Base.getproperty(d::HistoryDraw, key::Symbol)
  key === :score && return getfield(d, :components)
  key === :history && return d.state.history
  key === :parameters && return d.state.parameters
  key === :sources && return d.state.transmissions
  return getfield(d, key)
end
Base.propertynames(::HistoryDraw, private::Bool=false) =
  (:state, :components, :history, :parameters, :sources)
