function _epidemic_curve(h::History, state::Symbol)
  haskey(h.graph.outgoing, state) || throw(ArgumentError("Unknown state $state"))
  n = count(==(state), h.initial)
  times, counts = [h.window[1]], [n]
  for e in h
    edge = transition(h.graph, e.transition)
    delta = (edge.to == state) - (edge.from == state)
    iszero(delta) && continue
    n += delta
    if last(times) == e.time
      # Only the state after all tied jumps has positive duration.
      counts[end] = n
    else
      push!(times, e.time)
      push!(counts, n)
    end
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
  style = _state_style(h.graph, state)
  label --> h.graph.labels[state]
  linecolor --> get(plotattributes, :seriescolor, style.color)
  linestyle --> style.line
  linewidth --> 2.0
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

function _count_by_state(h::History, state::Symbol, time)
  _check_time(h, time, :right)
  haskey(h.graph.outgoing, state) || throw(ArgumentError("Unknown state $state"))
  n = count(==(state), h.initial)
  for e in h
    e.time > time && break
    edge = transition(h.graph, e.transition)
    n += (edge.to == state) - (edge.from == state)
  end
  return n
end

# Use the same pointwise credible bands as for the compact one-pass fits.
@recipe function f(fit::MCMC{DiseaseGraph}, state::Symbol, times;
                   burnin=1, thin=1, credibleinterval=0.95)
  g = fit.problem.model.graph
  histories = History[d.history for (_, _, d) in _retained(fit, burnin, thin)]
  style = _state_style(g, state)
  color = get(plotattributes, :seriescolor, style.color)
  linestyle --> style.line
  xguide --> "Time"
  yguide --> "Individuals"
  fillcolor --> color
  linecolor --> color
  fillalpha --> 0.4
  label --> g.labels[state]
  seriestype := :shape
  _epidemic_curve_distribution(histories, state, times; credibleinterval=credibleinterval)
end

@recipe function f(fit::MCMC{DiseaseGraph}, times)
  for state in fit.problem.model.graph.states
    @series begin
      fit, state, times
    end
  end
end
function _epidemic_curve_distribution(
  x::AbstractVector,
  state::Symbol,
  times;
  credibleinterval::Float64=0.95)
  !(0.0 <= credibleinterval <= 1.0) && error("`credibleinterval` must be between 0 and 1")
  ci = (1-credibleinterval)/2
  probabilities = [ci, 1-ci]
  q = similar(probabilities)
  # Only the counts are reordered. Reuse them at each time, leaving the
  # saved histories untouched and tracing the upper boundary backwards.
  counts = Vector{Int}(undef, length(x))
  band = Vector{Tuple{Float64,Float64}}(undef, 2 * length(times))
  for (t, time) in enumerate(times)
    @simd for i in eachindex(x)
      counts[i] = _count_by_state(x[i], state, time)
    end
    Statistics.quantile!(q, counts, probabilities)
    band[t] = (time, q[1])
    band[end-t+1] = (time, q[2])
  end
  return band
end

