function _source_groups(dates,logweights,cuts)
  groups = [Int[] for _ in 1:(length(cuts)+1)]
  for i in eachindex(dates)
    isfinite(logweights[i]) || continue
    push!(groups[searchsortedfirst(cuts,dates[i])],i)
  end
  return groups
end

# A column is conditional on both the episode and its date interval.
# Use the stored answers, so a sampled parent stays coupled to its history.
function _source_intervals(results,acquisition,cutpoints)
  reference = _comparison_reference(results)
  q = reference.question
  q isa InfectedBy && acquisition isa PosteriorResult &&
    acquisition.question isa InfectionDate && q.person == acquisition.question.person &&
    q.episode == acquisition.question.episode && _same_sample(reference,acquisition) ||
    throw(ArgumentError("Use the InfectionDate result for the same recipient, episode and draws"))
  start,stop = reference.window
  cutpoints isa Union{Tuple,AbstractVector} && !isempty(cutpoints) &&
    all(t -> t isa Real && isfinite(t) && start < t < stop,cutpoints) ||
    throw(ArgumentError("Choose one or more acquisition cutpoints inside the study window"))
  cuts = collect(Float64,cutpoints)
  issorted(cuts) && allunique(cuts) ||
    throw(ArgumentError("Use strictly increasing acquisition cutpoints"))

  # source_ranking checks that each named parent occurs once in the list
  # and all the answers refer to one recipient, episode and estimator.
  ranked = source_ranking(results)
  order = indexin(ranked.source, [r.question.other for r in results])
  labels = [_source_name(reference,j) for j in ranked.source]
  complete = first(ranked.complete)
  complete || push!(labels,"Other sources")
  dates = acquisition.draws.value
  logweights = acquisition.draws.conditional_logweight
  groups = _source_groups(dates,logweights,cuts)

  # A rare group of particles can have positive mass even when all its
  # weights underflow on the original scale. Normalize within each interval.
  logmass = fill(-Inf,length(groups))
  probabilities = fill(NaN,length(groups)+1,length(labels))
  # Distinguish zero support from a positive probability too small to
  # represent. In the latter case the annotation should still say <0.1%.
  positive = falses(size(probabilities))
  for (k,rows) in enumerate(groups)
    isempty(rows) && continue
    logs = view(logweights,rows)
    peak = maximum(logs)
    weights = exp.(logs .- peak)
    total = sum(weights)
    logmass[k] = peak + log(total)
    assigned = complete ? nothing : zeros(length(rows))
    for (j,index) in enumerate(order)
      values = view(results[index].draws.value,rows)
      probabilities[k,j] = sum(weights .* values) / total
      positive[k,j] = any(>(0),values)
      complete || (assigned .+= values)
    end
    if !complete
      # Subtract before averaging. A rare omitted link can vanish if we
      # first round the weighted share of the named sources to one.
      other = max.(0.,1 .- assigned)
      probabilities[k,end] = sum(weights .* other) / total
      positive[k,end] = any(>(0),other)
    end
  end
  probabilities[end,1:length(order)] .= ranked.probability
  positive[end,1:length(order)] .= isfinite.(ranked.log_joint_probability)
  if !complete
    probabilities[end,end] = sum(exp(logmass[k]) * probabilities[k,end]
                                 for k in eachindex(groups) if !isempty(groups[k]))
    positive[end,end] = any(view(positive,eachindex(groups),size(positive,2)))
  end
  return (; kind=:sources_by_date, labels, cuts, logmass, probabilities, positive)
end

function _cell_percentage(p,positive=p>0)
  isnan(p) && return "—"
  iszero(p) && return positive ? "<0.1%" : "0%"
  p >= 1 - 8eps() && return "100%"
  p < 0.001 && return "<0.1%"
  p > 0.999 && return ">99.9%"
  return percentage(p)
end

function _interval_labels(table)
  cuts = string.(map(t -> isinteger(t) && abs(t) < typemax(Int) ? Int(t) : t,table.cuts))
  labels = ["≤ $(first(cuts))"]
  append!(labels, ["($(cuts[i-1]), $(cuts[i])]" for i in 2:length(cuts)])
  push!(labels,"> $(last(cuts))")
  for (k,lp) in enumerate(table.logmass)
    share = isfinite(lp) && lp < log(0.001) ? "<0.1%" : _cell_percentage(exp(lp))
    labels[k] *= "\n$share"
  end
  push!(labels,"All dates\n100%")
  return labels
end

# Choose the more legible of black and white from the relative luminance
# of the cell. The upper end of the colour ramp can be user supplied.
function _cell_ink(p,high)
  isnan(p) && return :black
  function linear(c)
    v = 0.96 + p * (c - 0.96)
    return v <= 0.04045 ? v/12.92 : ((v+0.055)/1.055)^2.4
  end
  light = 0.2126 * linear(high.r) + 0.7152 * linear(high.g) + 0.0722 * linear(high.b)
  return (light+0.05)/0.05 > 1.05/(light+0.05) ? :black : :white
end

function _source_heatmap!(axis,results,acquisition,cutpoints;color,title,wrap)
  table = _source_intervals(results,acquisition,cutpoints)
  reference = first(results)
  heading = "Possible sources for $(reference.labels[reference.question.person])"
  estimator = reference.estimator === :conditional ? "Averaged links" : "Sampled links"
  mass = _history_probability(summary(reference).log_occurrence)
  subtitle = "$estimator · Episode $(reference.question.episode) ($mass)"
  _illustrative(reference) && (subtitle *= " · illustrative histories")
  subtitle *= "\nHeadings give the probability of each acquisition interval."
  question_heading!(axis,something(title,heading),subtitle,wrap)
  x,y = axes(table.probabilities)
  _plot_axis(axis,(; xticks=(x,_interval_labels(table)),yticks=(y,table.labels),
                    yreversed=true, xaxisposition=:top, xgridvisible=false, ygridvisible=false,
                    xticksvisible=false, yticksvisible=false))
  hidespines!(axis)
  marks = heatmap!(axis,x,y,table.probabilities;colormap=[:gray96,color],colorrange=(0.,1.),
                   nan_color=:gray83)
  vlines!(axis,collect(1.5:1:length(x)-0.5);color=:white,linewidth=2)
  hlines!(axis,collect(1.5:1:length(y)-0.5);color=:white,linewidth=2)
  vlines!(axis,[length(x)-0.5];color=colour(7),linewidth=1.4)
  # Cells include percentages, so the comparison survives monochrome printing.
  positions = [Point2f(i,j) for j in y for i in x]
  values = vec(table.probabilities)
  ink = _cell_ink.(values,Ref(Makie.to_color(color)))
  labels = _cell_percentage.(values,vec(table.positive))
  annotations = text!(axis,positions;text=labels,align=(:center,:center),fontsize=14,color=ink)
  limits!(axis,0.5,length(x)+0.5,length(y)+0.5,0.5)
  return (; axis,layers=(;marks,annotations),series=table,answer=summary.(results))
end
