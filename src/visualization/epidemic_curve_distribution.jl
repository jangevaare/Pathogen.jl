function _epidemic_curve_distribution(
  x::AbstractVector,
  state::DiseaseState,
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

@recipe function f(
  x::AbstractVector{Events{S}},
  state::DiseaseState,
  times;
  credibleinterval=0.95,
  thin=1,
  burnin=0)  where {
    S <: DiseaseStateSequence}
  xguide --> "Time"
  yguide --> "Individuals"
  label --> string(state)
  legend --> :topright
  fillcolor --> get(plotattributes, :seriescolor, _state_color(S, state))
  linecolor --> get(plotattributes, :seriescolor, _state_color(S, state))
  linestyle --> _state_style(S, state).line
  fillalpha --> 0.5
  linealpha --> 1.0
  seriestype := :shape
  _epidemic_curve_distribution(x[1+burnin:thin:end], state, times, credibleinterval=credibleinterval)
end

@recipe function f(
  x::AbstractVector{Events{S}},
  times;
  credibleinterval=0.95,
  thin=1,
  burnin=0) where {
    S <: DiseaseStateSequence}
  for s in convert(Tuple, S)
    @series begin
      credibleinterval := credibleinterval
      burnin := burnin
      thin := thin
      x, s, times
    end
  end
end

@recipe function f(
  x::MCMC{S},
  state::DiseaseState,
  times;
  credibleinterval=0.95,
  thin=1,
  burnin=0,
  bychain=false) where S <: DiseaseStateSequence
  if !bychain
    y = x.markov_chains[1].events[1+burnin:thin:end]
    for i in 2:length(x.markov_chains)
      append!(y, x.markov_chains[i].events[1+burnin:thin:end])
    end
    @series begin
      xguide --> "Time"
      yguide --> "Individuals"
      legend --> :topright
      label --> string(state)
      fillcolor --> get(plotattributes, :seriescolor, _state_color(S, state))
      linecolor --> get(plotattributes, :seriescolor, _state_color(S, state))
      linestyle --> _state_style(S, state).line
      fillalpha --> 0.5
      linealpha --> 1.0
      seriestype := :shape
      _epidemic_curve_distribution(y, state, times, credibleinterval=credibleinterval)
    end
  else
    for i in eachindex(x.markov_chains)
      @series begin
        burnin := burnin
        thin := thin
        credibleinterval := credibleinterval
        # Keep the state fill and match each outline to its chain trace.
        label --> "$state (chain $i)"
        linecolor --> get(plotattributes, :seriescolor, _style(i).color)
        linestyle --> _style(i).line
        fillalpha --> 0.2
        x.markov_chains[i].events, state, times
      end
    end
  end
end


@recipe function f(
  x::MCMC{S, M},
  times;
  credibleinterval=0.95,
  thin=1,
  burnin=0,
  bychain=false) where {
    S <: DiseaseStateSequence,
    M <: AbstractILM}
  for s in convert(Tuple, S)
    @series begin
      credibleinterval := credibleinterval
      burnin := burnin
      thin := thin
      bychain := bychain
      x, s, times
    end
  end
end
