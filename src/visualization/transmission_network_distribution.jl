# Plots treats NaN as a break in a path. Draw links of equal opacity in one
# series so dense networks don't require a separate series for every link.
function _network_paths(tn::TNDistribution, pop::Population)
  individuals(tn) == individuals(pop) || throw(DimensionMismatch("Network and population sizes must match"))
  px, py = pop.risks[!, :x], pop.risks[!, :y]
  paths = Dict{Float64, Tuple{Vector{Float64}, Vector{Float64}}}()
  for i in axes(tn.internal, 2), j in axes(tn.internal, 1)
    density = tn.internal[j, i]
    density > 0 || continue
    x, y = get!(paths, density) do
      Float64[], Float64[]
    end
    push!(x, px[i], px[j], NaN)
    push!(y, py[i], py[j], NaN)
  end
  return paths
end

@recipe function f(tn::TNDistribution,
                   pop::Population;
                   show_individuals=true::Bool)
  xguide --> ""
  yguide --> ""
  legend --> :none
  xlims --> extrema(pop.risks[!, :x]) .+ (sum(extrema(pop.risks[!, :x]).*(-1,1)) .* (-0.05, 0.05))
  ylims --> extrema(pop.risks[!, :y]) .+ (sum(extrema(pop.risks[!, :y]).*(-1,1)) .* (-0.05, 0.05))
  aspect_ratio := :equal
  axis --> nothing
  framestyle --> :box
  linecolor --> :black
  paths = _network_paths(tn, pop)
  for density in sort!(collect(keys(paths)))
    @series begin
      seriestype --> :path
      linealpha --> density
      paths[density]
    end
  end
  if show_individuals
    @series begin
      pop
    end
  end
end
