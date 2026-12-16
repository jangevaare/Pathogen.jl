function _epidemic_curve(h::History, state::Symbol)
  haskey(h.graph.outgoing, state) || throw(ArgumentError("Unknown state $state"))
  n = count(==(state), h.initial)
  times, counts = [h.window[1]], [n]
  for e in h
    edge = transition(h.graph, e.transition)
    delta = (edge.to == state) - (edge.from == state)
    iszero(delta) && continue
    n += delta
    push!(times, e.time)
    push!(counts, n)
  end
  if last(times) < h.window[2]
    push!(times, h.window[2])
    push!(counts, n)
  end
  return times, counts
end

@recipe function f(h::History, state::Symbol)
  xguide --> "Time"
  yguide --> "Individuals"
  label --> h.graph.labels[state]
  linecolor --> get(h.graph.colors, state, findfirst(==(state), h.graph.states))
  seriestype --> :steppost
  _epidemic_curve(h, state)
end

@recipe function f(h::History)
  for state in h.graph.states
    @series begin
      h, state
    end
  end
end
