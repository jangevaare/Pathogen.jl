function _parameter_traces(fit, name, burnin, thin)
  retained = _retained(fit, burnin, thin)
  names = _draw_names(fit, first(fit.markov_chains).current.parameters)
  index = findfirst(==(name), names)
  index === nothing && throw(ArgumentError("Choose an estimated parameter from $names"))
  traces = [(Int[], Float64[]) for _ in fit.markov_chains]
  for (c, sweep, draw) in retained
    x, y = traces[c]
    push!(x, sweep)
    push!(y, _draw_values(fit, draw.parameters)[index])
  end
  return traces
end

@recipe function f(name::Symbol, fit::MCMC; burnin=1, thin=1)
  xguide --> "Completed sweep"
  yguide --> string(name)
  legend --> :outerright
  for (i, points) in enumerate(_parameter_traces(fit, name, burnin, thin))
    @series begin
      label --> "Chain $i"
      seriescolor --> _style(i).color
      linestyle --> _style(i).line
      seriestype := :path
      points
    end
  end
end
