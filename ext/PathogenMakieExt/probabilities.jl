# A coloured cell is a snapshot at one query time. Give sparse queries
# their own tick marks and keep the first and last visits inside the axis.
function _snapshot_edges(times, window)
  if length(times) == 1
    half = (last(window) - first(window)) / 100
    return [only(times)-half, only(times)+half]
  end
  return [first(times); (times[1:end-1] .+ times[2:end]) ./ 2; last(times)]
end

# Use a sequential lightness scale for mass. A square-root colour scale
# keeps the tails visible next to a nearly certain count. Ticks are always
# probabilities on the original scale, shared across the whole matrix.
function _probability_map!(panel, x, y, mass; label, axis=(;), options...)
  layout = panel isa Axis ? nothing : GridLayout(panel)
  target = isnothing(layout) ? panel : layout[1,1]
  ax = _plot_axis(target, (; xgridvisible=false, ygridvisible=false, options...); axis)
  top = min(1., round(maximum(mass), RoundUp; sigdigits=1))
  marks = heatmap!(ax, x, y, mass; colorrange=(0f0,Float32(top)), colorscale=sqrt,
                   colormap=[:white, "#ADD6EB", "#569CC8", "#116098", "#082F58"])
  limits!(ax, first(x), last(x), first(y), last(y))
  if !isnothing(layout)
    ticks = top .* [0., .01, .05, .1, .25, .5, .75, 1.]
    labels = [string(replace(string(round(100p; sigdigits=3)), r"\.0$"=>""), "%") for p in ticks]
    # Makie stores colour limits in Float32. Match that precision so a
    # rounded upper limit such as 0.04 cannot exclude its own tick.
    Colorbar(layout[1,2], marks; label, ticks=(Float32.(ticks),labels),
             ticklabelsize=12, labelsize=14)
  end
  return (; axis=ax, marks)
end

function _count_grid(times,edges,dates,counts,probabilities)
  cells = zeros(length(times),length(edges)-1)
  for i in eachindex(dates)
    column = searchsortedfirst(times,dates[i])
    row = searchsortedfirst(edges,counts[i]-0.5)
    cells[column,row] = probabilities[i]
  end
  return cells
end

# Put one row at each possible integer count. A gap, however wide, only
# needs one white row between its two bounding edges.
function _count_probabilities!(panel, curve; title, time, axis, sample)
  prevalence = curve.quantity === :prevalence
  table, mass = curve.table, curve.distribution
  times = prevalence ? table.time : table.left
  x = prevalence ? _snapshot_edges(times,curve.window) : [times; last(table.right)]
  counts = unique(mass.count)
  y = sort!(unique!([counts .- 0.5; counts .+ 0.5]))
  dates = prevalence ? mass.time : mass.left
  values = _count_grid(times,y,dates,mass.count,mass.probability)
  first_count, last_count = extrema(counts)
  yticks = last_count-first_count <= 10 ? (first_count:last_count) : Makie.automatic
  xticks = prevalence && length(times) <= 8 ? times : Makie.automatic
  ylabel = prevalence ? "People" : "Episodes"
  unit = prevalence ? "at each time" : "per interval (left, right]"
  subtitle = "$sample counts $unit  ·  Each column sums to 100%"
  view = _probability_map!(panel, x, y, values; label="Probability", title, subtitle,
                           xlabel="Study time", ylabel, xticks, yticks, axis)
  _clock!(view.axis, time)
  return view.axis
end

# Keep parameters paired by saved history. Multiplying the two marginal
# distributions would destroy precisely the dependence we want to see.
function _parameter_grid(result, indices, bins)
  result.question isa ParameterValue && result.distribution.kind === :continuous ||
    throw(ArgumentError("Choose two continuous parameter results."))
  lower, upper = extrema(view(result.draws.value,indices))
  lower < upper || throw(ArgumentError("Each parameter must vary across supported histories."))
  edges = collect(range(lower, upper; length=bins+1))
  allunique(edges) || throw(ArgumentError("Choose fewer bins to separate the parameter values."))
  return edges
end

# Work with concrete columns throughout the loop over saved draws.
function _parameter_mass(xedges,yedges,x,y,weights,supported)
  bins = length(xedges)-1
  probabilities = zeros(bins, bins)
  for i in supported
    # Left-closed bins, with the maximum included in the final bin.
    col = min(bins, searchsortedlast(xedges, x[i]))
    row = min(bins, searchsortedlast(yedges, y[i]))
    probabilities[col,row] += weights[i]
  end
  return probabilities
end

function _parameter_label(result)
  return isempty(result.units) ? result.label : "$(result.label) ($(result.units))"
end

function Pathogen.posteriorplot!(panel, x::PosteriorResult, y::PosteriorResult;
                                 bins=40, title="Joint parameter distribution", axis=(;))
  _same_sample(x,y) ||
    throw(ArgumentError("Use two parameters from the same fit and selection of draws."))
  bins isa Integer && bins > 0 || throw(ArgumentError("Choose a positive number of bins per axis."))
  supported = findall(isfinite, x.draws.logweight)
  xedges = _parameter_grid(x, supported, bins)
  yedges = _parameter_grid(y, supported, bins)
  probabilities = _parameter_mass(xedges,yedges,x.draws.value,y.draws.value,x.draws.weight,supported)
  sample = _illustrative(x) ? "Illustrative histories" : "Posterior"
  subtitle = "$sample  ·  Probability per cell  ·  All cells together sum to 100%"
  ax, marks = _probability_map!(panel, xedges, yedges, probabilities; title, subtitle,
                                label="Probability per cell", xlabel=_parameter_label(x),
                                ylabel=_parameter_label(y), axis)
  series = (; xedges, yedges, probabilities)
  return (; axis=ax, layers=(; marks), series)
end

function Pathogen.posteriorplot(x::PosteriorResult, y::PosteriorResult; figure=(;), kwargs...)
  fig = Figure(; merge((size=(740,440),),figure)...)
  posteriorplot!(fig[1,1], x, y; kwargs...)
  return fig
end
