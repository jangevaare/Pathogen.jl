import Distributions

# All outcome probabilities and interval limits come from the numerical
# result. These views never refit an outbreak or draw alternative parents.
const QuestionPosition = Union{Makie.GridPosition,Makie.GridSubposition}
const QuestionCollection = AbstractVector{<:PosteriorResult}
const QuestionInput = Union{PosteriorResult,QuestionCollection}

function question_number(value)
  ismissing(value) && return "unavailable"
  return chopsuffix(string(round(value;sigdigits=4)), ".0")
end

function question_lines(text, width)
  lines = String[]
  line = ""
  for word in split(text)
    if !isempty(line) && length(line)+1+length(word) > width
      push!(lines,line)
      line = ""
    end
    line = isempty(line) ? word : string(line," ",word)
  end
  push!(lines,line)
  return join(lines,"\n")
end

question_axis(position,settings) = _plot_axis(position,(;);axis=settings)

function question_heading!(axis,title,subtitle,wrap)
  isempty(axis.title[]) && (axis.title[] = question_lines(title,wrap))
  if isempty(axis.subtitle[])
    axis.subtitle[] = join((question_lines(line,wrap+12) for line in split(subtitle,'\n')),"\n")
  end
  return nothing
end

function question_subtitle(result)
  answer = summary(result)
  start,stop = result.window
  horizon = "Study $(question_number(start)) to $(question_number(stop))"
  method = result.estimator === :draw ? "draw estimator" : "conditional estimator"
  population = if result.selection.method === :particles
    "$(answer.draws) weighted particles"
  elseif _illustrative(result)
    answer.draws == 1 ? "1 illustrative history" : "$(answer.draws) illustrative histories"
  elseif answer.used == answer.draws
    answer.draws == 1 ? "1 history" : "$(answer.draws) histories"
  else
    "$(answer.used) of $(answer.draws) histories"
  end
  lines = ["$horizon  ·  $population  ·  $method"]
  if result.question isa InfectedBy && result.distribution.kind === :binary
    return first(lines) * "\nProbability of episode  ·  $(_history_probability(answer.log_occurrence))"
  end
  if result.conditioning != "all histories"
    mass = _history_probability(answer.log_occurrence)
    condition = "Given $(result.conditioning) ($mass)"
    if result.question isa Union{InfectionDate,InfectedBy} && answer.used < answer.draws
      condition *= "  ·  No such episode $(percentage(1-answer.occurrence))"
    elseif result.question isa ReproductionNumber
      condition *= "  ·  Empty cohort $(percentage(1-answer.occurrence))"
    end
    push!(lines,condition)
  end
  if !ismissing(answer.joint_probability) && answer.occurrence < 1 && answer.used > 0
    joint_mass = _history_probability(answer.log_joint_probability)
    push!(lines,"Yes across all histories  $joint_mass")
  elseif !ismissing(answer.median)
    lower,upper = question_number(answer.lower),question_number(answer.upper)
    push!(lines,"Median $(question_number(answer.median))  ·  $(percentage(answer.level)) credible interval [$lower, $upper]")
  end
  result.question isa ReproductionNumber &&
    push!(lines,"Episodes still active at the cutoff may have later children.")
  return join(lines,"\n")
end

const PROBABILITY_TICKS = (collect(0.:0.25:1.),["0%","25%","50%","75%","100%"])
function probability_scale!(axis;horizontal=false)
  if horizontal
    axis.xticks[] = PROBABILITY_TICKS
    xlims!(axis,0,1)
  else
    axis.yticks[] = PROBABILITY_TICKS
    ylims!(axis,0,1)
  end
end

binary_labels(q::EverInfected) = ("No acquisition","Acquired")
binary_labels(q::InfectiousAt) = ("Not infectious","Infectious")
binary_labels(q::Before) = ("Later or tied","Earlier")
binary_labels(q::TransmissionRoute) = ("Other route","Selected route")
binary_labels(q::CustomQuestion) = ("No","Yes")

_source_name(result,index) = iszero(index) ? "Outside" : result.labels[index]
_absence(episode) = episode == 2 ? "No second episode" : "No episode $episode"

# Put the requested person first in both groups. With a large roster,
# retain outside and the leading alternatives on the original scale.
function source_panel!(axis,result,color)
  ranked = source_ranking(result)
  requested = result.question.other
  order = unique([requested; 0; ranked.source])
  shown = first(order,4)
  names = [_source_name(result,i) for i in shown]
  rows = ranked[Int.(indexin(shown,ranked.source)),:]
  conditional = Float64.(rows.probability)
  absence = -expm1(summary(result).log_occurrence)
  unconditional = [rows.joint_probability; absence]
  n = length(shown)
  labels = [question_lines(name,19) for name in names]
  # A complete case series has identical denominators. Check the actual
  # draws so rounding a rare absence to zero cannot hide a second group.
  both = !all(result.draws.defined)
  ticks = both ? [labels;labels;_absence(result.question.episode)] : labels
  positions = both ? [collect(1:n);collect(n+2:2n+2)] : collect(1:n)
  axis.yticks[] = (positions,ticks)
  axis.ygridvisible[] = false
  label = length(order) > n ? "Probability  ·  $n of $(length(order)) sources shown" : "Probability"
  _plot_axis(axis,(;xlabel=label))
  colors = [i == requested ? color : colour(7) for i in shown]
  values = both ? [conditional;unconditional] : conditional
  marks = barplot!(axis,positions,values;direction=:x,width=0.65,
                   color=both ? [colors;colors;colour(2)] : colors)
  # A joint probability can underflow even though the episode occurred.
  logs = rows.log_joint_probability .- summary(result).log_occurrence
  if both
    for (y,message) in ((0,"Given the episode"), (n+1,"All histories"))
      text!(axis,0,y;text=message,fontsize=13,font=:bold,align=(:left,:center))
    end
    append!(logs,rows.log_joint_probability)
    push!(logs,log(absence))
  end
  for (y,v,logp) in zip(positions,values,logs)
    inside = v >= 0.66
    text!(axis,v,y;text=_history_probability(logp),fontsize=12,
          align=(inside ? :right : :left,:center),offset=(inside ? -4 : 4,0),
          color=inside ? :white : axis.xticklabelcolor[])
  end
  ylims!(axis,last(positions)+0.6,both ? -0.5 : 0.4)
  probability_scale!(axis;horizontal=true)
  return (;marks,names,conditional,unconditional)
end

function binary_panel!(axis,result,color)
  probabilities = result.distribution.probabilities
  categories = binary_labels(result.question)
  answer = summary(result)
  yes = _history_probability(answer.log_joint_probability - answer.log_occurrence)
  axis.yticks[] = ([1,2], ["$(categories[1])   $(percentage(probabilities[1]))",
                           "$(categories[2])   $yes"])
  _plot_axis(axis,(;xlabel="Posterior probability"))
  axis.ygridvisible[] = false
  marks = barplot!(axis,[1,2],probabilities; direction=:x,width=0.56,color=[colour(7),color])
  ylims!(axis,0.35,2.65)
  probability_scale!(axis;horizontal=true)
  return (; marks)
end

function _example_marks!(axis,examples)
  isnothing(examples) && return
  actual = collect(skipmissing([e.answer for e in examples]))
  isempty(actual) && return
  distinct = unique(actual)
  _circles!(axis,distinct,fill(0.04,length(distinct));color=colour(2),
           markersize=13,label="Selected histories")
  for x in distinct
    n = count(==(x),actual)
    n > 1 && text!(axis,x,0.04;text="×$n",offset=(8,0),align=(:left,:center),fontsize=13)
  end
end

function mass_panel!(axis,result,color,prior;group_from=nothing)
  values = result.distribution.values
  probabilities = result.distribution.probabilities
  # Integrated counts can have tiny but positive mass all the way
  # to the size of the roster. Pool only for display, at a stated cut.
  grouped = group_from !== nothing && maximum(values) > group_from
  if grouped
    k = searchsortedfirst(values,group_from)
    values = [values[1:k-1]; Float64(group_from)]
    probabilities = [probabilities[1:k-1]; sum(@view probabilities[k:end])]
  end
  xlabel = isempty(result.units) ? "Outcome" : uppercasefirst(result.units)
  _plot_axis(axis,(;xlabel,ylabel="Posterior probability"))
  axis.xgridvisible[] = false
  width = length(values) > 1 ? 0.7*minimum(diff(values)) : 0.7
  result.outcome === :count && (width = 0.7)
  marks = barplot!(axis,values,probabilities;width,color)
  if result.outcome === :count
    upper = maximum(values)
    xlims!(axis,-0.65,upper+0.65)
    if grouped
      stop = Int(group_from)
      step = stop <= 12 ? 1 : cld(stop,4)
      ticks = [collect(0:step:stop-step); stop]
      labels = string.(ticks)
      labels[end] = "≥$stop"
      axis.xticks[] = (ticks,labels)
    elseif upper <= 12
      axis.xticks[] = collect(0:Int(upper))
    end
  elseif length(values) <= 8
    axis.xticks[] = values
  end
  peak = maximum(probabilities)
  overlay = if !isnothing(prior)
    masses = Distributions.pdf.(Ref(prior),values)
    peak = max(peak,maximum(masses))
    _circles!(axis,values,masses;
             color=colour(2),markersize=14,label="Prior mass at shown values")
  end
  if length(values) <= 8
    for (x,p) in zip(values,probabilities)
      text!(axis,x,p;text=percentage(p),fontsize=12,align=(:center,p > 0.90 ? :top : :bottom),
            offset=(0,p > 0.90 ? -5 : 5))
    end
    probability_scale!(axis)
  else
    # For a count spread across many outcomes, use the height of the
    # tallest bar or prior marker. Keep zero as the visual baseline.
    axis.ytickformat[] = ticks -> percentage.(ticks)
    ylims!(axis,0,clamp(1.15peak,0.1,1.))
  end
  return (; marks, overlay)
end

function _cdf_corner(left, right, posterior_median, prior_median, logscale)
  middle = logscale ? sqrt(left)*sqrt(right) : left/2 + right/2
  return max(posterior_median, prior_median) < middle ? :rb : :lt
end

function cumulative_panel!(axis,result,color,prior,logscale)
  answer, distribution = summary(result),result.distribution
  values = distribution.values
  xlabel = isempty(result.units) ? "Value" : uppercasefirst(result.units)
  _plot_axis(axis,(;xlabel,ylabel="Probability at or below"))
  if logscale
    minimum(values) > 0 || throw(ArgumentError("A logarithmic axis requires positive outcomes"))
    # A fresh linear axis starts at zero. Give it a positive interval
    # before changing scale, then let the plotted values set the limits.
    xlims!(axis, 1., 10.)
    axis.xscale[] = log10
  end
  if answer.lower < answer.upper
    vspan!(axis,answer.lower,answer.upper;color=(color,0.12))
  end
  vlines!(axis,[answer.median];color=colour(7),linestyle=:dash,linewidth=1.5)
  # Include both ends of every jump, including the first observed date.
  # The vertical line remains meaningful even for a single pinned date.
  ordinates = [0.; repeat(distribution.cdf;inner=2)[1:end-1]]
  marks = lines!(axis,repeat(values;inner=2),ordinates; color,linewidth=2.5)
  length(values) <= 60 && _circles!(axis,values,distribution.cdf; color,markersize=9)
  corner = :lt
  overlay = if !isnothing(prior)
    left,right = Distributions.quantile.(Ref(prior),[0.01,0.99])
    if !isfinite(left) || !isfinite(right) || (logscale && left <= 0)
      throw(ArgumentError("Choose a prior with finite quantiles on the selected scale"))
    end
    grid = range(min(left,first(values)),max(right,last(values));length=301)
    # With a long right tail the curves can reach nearly 100% under a
    # top-left key. Use the opposite corner if both medians lie to the left.
    corner = _cdf_corner(first(grid), last(grid), answer.median,
                         Distributions.quantile(prior,0.5), logscale)
    lines!(axis,grid,Distributions.cdf.(Ref(prior),grid);
           color=colour(2),linewidth=2,linestyle=:dashdot,label="Prior distribution")
  end
  logscale && xlims!(axis, nothing, nothing)
  probability_scale!(axis)
  return (; marks, overlay), corner
end

function explanation_panel!(axis,result,color)
  hidespines!(axis)
  hidedecorations!(axis)
  answer = summary(result)
  if length(result.distribution.values) == 1
    headline = "Every defined history gives $(question_number(only(result.distribution.values))) $(result.units)."
    explanation = ""
  elseif result.distribution.kind === :empty
    headline = "No defined answer"
    explanation = answer.diagnostic
  else
    headline = "Mean  $(question_number(answer.estimate))"
    explanation = "$(result.units)\nOnly the mean is available for this estimate."
  end
  text!(axis,0.5,0.62; text=question_lines(headline,34),space=:relative,align=(:center,:center),fontsize=17,color)
  marks = text!(axis,0.5,0.38; text=question_lines(explanation,40),space=:relative,align=(:center,:center),fontsize=14)
  return (; marks)
end

function Pathogen.posteriorplot!(axis::Axis,result::PosteriorResult;
                                 color=colour(1),title=result.label,wrap=48,prior=nothing,
                                 logscale=false,examples=nothing,report_window=nothing,
                                 group_from=nothing)
  kind = result.distribution.kind
  if group_from !== nothing
    kind === :count && group_from isa Integer && !(group_from isa Bool) &&
      0 < group_from <= typemax(Int) ||
      throw(ArgumentError("Set group_from to a positive integer for a count distribution"))
  end
  if !isnothing(prior) && !(result.question isa ParameterValue && kind in (:continuous,:discrete))
    throw(ArgumentError("Use a prior overlay for an estimated parameter with a distribution"))
  end
  if logscale && kind !== :continuous
    throw(ArgumentError("Use a logarithmic scale for a continuous distribution"))
  end
  if !isnothing(examples)
    examples isa RealizationSet && examples.result === result ||
      throw(ArgumentError("Supply examples chosen for this posterior result"))
    kind === :continuous || throw(ArgumentError("Overlay selected values on a continuous distribution"))
  end
  if !isnothing(report_window) && !(result.question isa InfectionDate && kind === :continuous)
    throw(ArgumentError("A report window applies to an infection date distribution"))
  end
  question_heading!(axis,title,question_subtitle(result),wrap)
  if !isnothing(report_window)
    left,right = report_window
    left <= right || throw(ArgumentError("Supply an increasing report window"))
    vspan!(axis,left,right;color=(colour(2),0.15),label="Reported window")
  end
  sparse = kind === :continuous && length(result.distribution.values) <= 8 &&
           isnothing(prior) && !logscale && !(result.question isa ParameterValue)
  corner = :lt
  layers = if kind === :binary && result.question isa InfectedBy
    source_panel!(axis,result,color)
  elseif kind === :binary
    binary_panel!(axis,result,color)
  elseif kind in (:continuous,:count) && length(result.distribution.values) == 1 &&
         isnothing(prior) && !logscale && isnothing(examples) && isnothing(report_window)
    explanation_panel!(axis,result,color)
  elseif kind in (:count,:discrete) || sparse
    mass_panel!(axis,result,color,prior;group_from)
  elseif kind === :continuous
    panel, corner = cumulative_panel!(axis,result,color,prior,logscale)
    panel
  else
    explanation_panel!(axis,result,color)
  end
  _example_marks!(axis,examples)
  if !isnothing(prior) || !isnothing(report_window) ||
     (!isnothing(examples) && any(e -> !ismissing(e.answer),examples))
    axislegend(axis;position=corner,labelsize=12)
  end
  return (; axis, layers, series=result.distribution, answer=summary(result))
end

function Pathogen.posteriorplot!(position::QuestionPosition,data::QuestionInput;axis=(;),kwargs...)
  return Pathogen.posteriorplot!(question_axis(position,axis),data;kwargs...)
end

function Pathogen.posteriorplot(data::QuestionInput; figure=(;),kwargs...)
  both = data isa PosteriorResult && data.question isa InfectedBy && !all(data.draws.defined)
  fig = Figure(;merge((size=(720,both ? 490 : 390),),figure)...)
  Pathogen.posteriorplot!(fig[1,1],data;kwargs...)
  return fig
end

Makie.plot(result::PosteriorResult;kwargs...) = Pathogen.posteriorplot(result;kwargs...)

# Matching the requested burn-in alone would let a ranking combine
# different samples if a chain continued between the two calls.
function _same_sample(reference,result)
  result.fit === reference.fit && result.selection == reference.selection || return false
  keys = reference.fit isa ParticleFit ? (:particle, :ancestor, :logweight) :
                                         (:chain, :sweep, :logweight)
  return all(k -> result.draws[!,k] == reference.draws[!,k], keys)
end

function _comparison_reference(results)
  isempty(results) && throw(ArgumentError("Choose at least one posterior result"))
  reference = first(results)
  all(r -> _same_sample(reference,r), results) ||
    throw(ArgumentError("Compare questions from the same fit and selection of draws"))
  all(result -> !ismissing(summary(result).estimate), results) ||
    throw(ArgumentError("At least one question is undefined. Display its individual result first."))
  return reference
end

function comparison_table(results)
  reference = _comparison_reference(results)
  questions = [r.question for r in results]
  first_question = first(questions)
  probabilities = [summary(result).estimate for result in results]
  names = reference.labels
  if all(q -> q isa InfectedBy,questions)
    ranked = source_ranking(results)
    labels = [_source_name(reference,i) for i in ranked.source]
    probabilities = ranked.probability
    title = "Possible sources for $(names[first_question.person]), episode $(first_question.episode)"
    subtitle = "Given $(reference.conditioning) ($(_history_probability(summary(reference).log_occurrence)))"
    first(ranked.complete) || (subtitle *= "  ·  Selected sources only")
  elseif all(q -> q isa InfectiousAt && q.person == first_question.person,questions)
    times = [isnothing(q.time) ? last(reference.window) : q.time for q in questions]
    allunique(times) || throw(ArgumentError("Use one result per time"))
    order = sortperm(times)
    title = "Was $(names[first_question.person]) infectious?"
    subtitle = "State immediately after events at each time"
    return (; kind=:time, x=times[order], probabilities=probabilities[order], title, subtitle)
  elseif all(q -> q isa EverInfected,questions) || all(q -> q isa InfectiousAt,questions)
    times = [isnothing(q.time) ? last(reference.window) : q.time for q in questions]
    allequal(times) || throw(ArgumentError("Use one time when comparing different people"))
    labels = [names[q.person] for q in questions]
    title = first_question isa EverInfected ?
      "Who acquired infection by time $(first(times))?" : "Who was infectious at time $(first(times))?"
    subtitle = "Study window $(first(reference.window)) to $(last(reference.window))"
  else
    throw(ArgumentError("Compare acquisition, infectious status or source questions of the same kind"))
  end
  allunique(labels) || throw(ArgumentError("Use each person or source once"))
  order = sortperm(probabilities)
  return (; kind=:ranking, labels=labels[order], probabilities=probabilities[order], title, subtitle)
end

# Test results belong to the observation process. A vertical mark indicates
# when a test was scheduled, leaving the probability axis for latent status.
function visit_marks!(axis,visits,window)
  groups = (positive=Float64[], negative=Float64[], missed=Float64[])
  for (time,result) in visits
    time isa Real && first(window) <= time <= last(window) ||
      throw(ArgumentError("Visit times must lie within follow-up"))
    result isa Union{Bool,Missing} ||
      throw(ArgumentError("Use true for positive, false for negative or missing for a missed visit"))
    times = ismissing(result) ? groups.missed : result ? groups.positive : groups.negative
    push!(times,time)
  end
  marks = map(values(groups),("Positive test","Negative test","Missed visit"),
              (2,3,7),(:solid,:dash,:dot)) do times,label,index,style
    isempty(times) && return nothing
    vlines!(axis,times;color=colour(index),linestyle=style,linewidth=2,label)
  end
  any(!isnothing,marks) && axislegend(axis;position=:rt,labelsize=12)
  return marks
end

function Pathogen.posteriorplot!(axis::Axis,results::QuestionCollection;
                                 color=colour(1),title=nothing,wrap=48,visits=nothing,
                                 acquisition=nothing,cutpoints=nothing)
  if !isnothing(acquisition) || !isnothing(cutpoints)
    isnothing(visits) || throw(ArgumentError("Mark visits on an infectious status curve"))
    return _source_heatmap!(axis,results,acquisition,cutpoints;color,title,wrap)
  end
  table = comparison_table(results)
  if !isnothing(visits) && table.kind !== :time
    throw(ArgumentError("Mark tests on an infectious status curve for one person"))
  end
  methods = unique(string(result.estimator) for result in results)
  subtitle = string(table.subtitle,"  ·  ",join(methods," and ")," estimator")
  _illustrative(first(results)) && (subtitle *= "  ·  illustrative histories")
  question_heading!(axis,something(title,table.title),subtitle,wrap)
  observations = isnothing(visits) ? nothing : visit_marks!(axis,visits,first(results).window)
  if table.kind === :time
    _plot_axis(axis,(;xlabel="Time",ylabel="Probability infectious"))
    marks = _circles!(axis,table.x,table.probabilities;color,markersize=10)
    probability_scale!(axis)
  else
    positions = collect(eachindex(table.labels))
    ticks = ["$(table.labels[i])   $(percentage(table.probabilities[i]))" for i in positions]
    axis.yticks[] = (positions,ticks)
    _plot_axis(axis,(;xlabel="Posterior probability"))
    axis.ygridvisible[] = false
    marks = _circles!(axis,table.probabilities,positions;color,markersize=14)
    ylims!(axis,0.35,last(positions)+0.65)
    probability_scale!(axis;horizontal=true)
  end
  return (; axis, layers=(; marks,observations), series=table, answer=summary.(results))
end
