import Distributions

# All outcome probabilities and interval limits come from the numerical
# result. These views never refit an outbreak or draw alternative parents.
const QuestionPosition = Union{Makie.GridPosition,Makie.GridSubposition}
const QuestionCollection = AbstractVector{<:PosteriorResult}
const QuestionInput = Union{PosteriorResult,QuestionCollection}

function question_number(value)
  ismissing(value) && return "unavailable"
  return string(round(value;sigdigits=4))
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

function question_axis(position,settings)
  defaults = (titlealign=:left,titlesize=18,subtitlesize=13,subtitlegap=5,titlegap=13,
              xlabelsize=14,ylabelsize=14,xticklabelsize=13,yticklabelsize=13)
  axis = Axis(position;merge(defaults,settings)...)
  hidespines!(axis,:t,:r)
  return axis
end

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
  population = result.selection.method === :particles ?
    "$(answer.draws) weighted particles" : "$(answer.used) of $(answer.draws) histories"
  lines = ["$horizon  ·  $population  ·  $method"]
  if result.conditioning != "all histories"
    mass = _history_probability(answer.log_occurrence)
    condition = "Given $(result.conditioning) ($mass)"
    if result.question isa Union{InfectionDate,InfectedBy}
      condition *= "  ·  No such episode $(percentage(1-answer.occurrence))"
    elseif result.question isa ReproductionNumber
      condition *= "  ·  Empty cohort $(percentage(1-answer.occurrence))"
    end
    push!(lines,condition)
  end
  if !ismissing(answer.joint_probability) && answer.occurrence < 1 && answer.used > 0
    joint_mass = _history_probability(answer.log_occurrence + log(answer.estimate))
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
binary_labels(q::InfectedBy) = ("Other source","Selected source")
binary_labels(q::TransmissionRoute) = ("Other route","Selected route")
binary_labels(q::CustomQuestion) = ("No","Yes")

function binary_panel!(axis,result,color)
  probabilities = result.distribution.probabilities
  categories = binary_labels(result.question)
  axis.yticks[] = ([1,2],["$(categories[i])   $(percentage(probabilities[i]))" for i in 1:2])
  axis.xlabel[] = "Posterior probability"
  axis.ygridvisible[] = false
  marks = barplot!(axis,[1,2],probabilities; direction=:x,width=0.56,color=[colour(7),color])
  ylims!(axis,0.35,2.65)
  probability_scale!(axis;horizontal=true)
  return (; marks)
end

function mass_panel!(axis,result,color,prior)
  values = result.distribution.values
  probabilities = result.distribution.probabilities
  axis.xlabel[] = isempty(result.units) ? "Outcome" : uppercasefirst(result.units)
  axis.ylabel[] = "Posterior probability"
  axis.xgridvisible[] = false
  width = length(values) > 1 ? 0.7*minimum(diff(values)) : 0.7
  result.outcome === :count && (width = 0.7)
  marks = barplot!(axis,values,probabilities;width,color)
  if result.outcome === :count
    upper = maximum(values)
    xlims!(axis,-0.65,upper+0.65)
    upper <= 12 && (axis.xticks[] = collect(0:Int(upper)))
  elseif length(values) <= 8
    axis.xticks[] = values
  end
  overlay = if !isnothing(prior)
    scatter!(axis,values,Distributions.pdf.(Ref(prior),values);
             color=colour(2),marker=:diamond,markersize=14,label="Prior mass at shown values")
  end
  if length(values) <= 8
    for (x,p) in zip(values,probabilities)
      text!(axis,x,p;text=percentage(p),fontsize=12,align=(:center,p > 0.90 ? :top : :bottom),
            offset=(0,p > 0.90 ? -5 : 5))
    end
  end
  probability_scale!(axis)
  return (; marks, overlay)
end

function cumulative_panel!(axis,result,color,prior,logscale,examples,report_window)
  answer, distribution = summary(result),result.distribution
  values = distribution.values
  axis.ylabel[] = "Probability at or below"
  axis.xlabel[] = isempty(result.units) ? "Value" : uppercasefirst(result.units)
  if logscale
    minimum(values) > 0 || throw(ArgumentError("A logarithmic axis requires positive outcomes"))
    # A fresh linear axis starts at zero. Give it a positive interval
    # before changing scale, then let the plotted values set the limits.
    xlims!(axis, 1., 10.)
    axis.xscale[] = log10
  end
  if !isnothing(report_window)
    left,right = report_window
    left <= right || throw(ArgumentError("Supply an increasing report window"))
    vspan!(axis,left,right;color=(colour(2),0.15),label="Reported window")
  end
  if answer.lower < answer.upper
    vspan!(axis,answer.lower,answer.upper;color=(color,0.12))
  end
  vlines!(axis,[answer.median];color=colour(7),linestyle=:dash,linewidth=1.5)
  # Include both ends of every jump, including the first observed date.
  # The vertical line remains meaningful even for a single pinned date.
  ordinates = [0.; repeat(distribution.cdf;inner=2)[1:end-1]]
  marks = lines!(axis,repeat(values;inner=2),ordinates; color,linewidth=2.5)
  length(values) <= 60 && scatter!(axis,values,distribution.cdf; color,markersize=9)
  overlay = if !isnothing(prior)
    left,right = Distributions.quantile.(Ref(prior),[0.01,0.99])
    if !isfinite(left) || !isfinite(right) || (logscale && left <= 0)
      throw(ArgumentError("Choose a prior with finite quantiles on the selected scale"))
    end
    grid = range(min(left,first(values)),max(right,last(values));length=301)
    lines!(axis,grid,Distributions.cdf.(Ref(prior),grid);
           color=colour(2),linewidth=2,linestyle=:dashdot,label="Prior distribution")
  end
  if !isnothing(examples)
    actual = collect(skipmissing([e.answer for e in examples]))
    isempty(actual) || scatter!(axis,actual,fill(0.035,length(actual));
       color=colour(2),marker=:utriangle,markersize=13,label="Selected histories")
  end
  logscale && xlims!(axis, nothing, nothing)
  probability_scale!(axis)
  return (; marks, overlay)
end

function explanation_panel!(axis,result,color)
  hidespines!(axis)
  hidedecorations!(axis)
  answer = summary(result)
  if result.distribution.kind === :empty
    headline = "No defined answer"
    explanation = answer.diagnostic
  else
    headline = "Mean  $(question_number(answer.estimate))"
    explanation = "$(result.units)\nOnly the mean is available for this estimate."
  end
  text!(axis,0.5,0.62; text=headline,space=:relative,align=(:center,:center),fontsize=22,color)
  marks = text!(axis,0.5,0.38; text=explanation,space=:relative,align=(:center,:center),fontsize=14)
  return (; marks)
end

function Pathogen.posteriorplot!(axis::Axis,result::PosteriorResult;
                                 color=colour(1),title=result.label,wrap=48,prior=nothing,
                                 logscale=false,examples=nothing,report_window=nothing)
  kind = result.distribution.kind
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
  layers = if kind === :binary
    binary_panel!(axis,result,color)
  elseif kind in (:count,:discrete)
    mass_panel!(axis,result,color,prior)
  elseif kind === :continuous
    cumulative_panel!(axis,result,color,prior,logscale,examples,report_window)
  else
    explanation_panel!(axis,result,color)
  end
  if !isnothing(prior) || !isnothing(report_window) ||
     (!isnothing(examples) && any(e -> !ismissing(e.answer),examples))
    axislegend(axis;position=:lt,labelsize=12)
  end
  return (; axis, layers, series=result.distribution, answer=summary(result))
end

function Pathogen.posteriorplot!(position::QuestionPosition,data::QuestionInput;axis=(;),kwargs...)
  return Pathogen.posteriorplot!(question_axis(position,axis),data;kwargs...)
end

function Pathogen.posteriorplot(data::QuestionInput; figure=(;),kwargs...)
  fig = Figure(;merge((size=(720,390),),figure)...)
  Pathogen.posteriorplot!(fig[1,1],data;kwargs...)
  return fig
end

Makie.plot(result::PosteriorResult;kwargs...) = Pathogen.posteriorplot(result;kwargs...)

# A ranking needs a common denominator. In particular, grouping by the
# proposed parent is valid only for one recipient and the same episode.
function comparison_table(results)
  isempty(results) && throw(ArgumentError("Choose at least one posterior result"))
  reference = first(results)
  # A fit can continue after the first answer was read. Matching the
  # requested burn-in alone would let a ranking combine different draws.
  columns = reference.fit isa ParticleFit ? (:particle, :ancestor, :logweight) :
                                           (:chain, :sweep, :logweight)
  function same_sample(result)
    result.fit === reference.fit && result.selection == reference.selection || return false
    return all(name -> result.draws[!, name] == reference.draws[!, name], columns)
  end
  all(same_sample, results) ||
    throw(ArgumentError("Compare questions from the same fit and selection of draws"))
  all(result -> !ismissing(summary(result).estimate),results) ||
    throw(ArgumentError("At least one question is undefined. Display its individual result first."))
  questions = [r.question for r in results]
  first_question = first(questions)
  probabilities = [summary(result).estimate for result in results]
  names = reference.labels
  if all(q -> q isa InfectedBy,questions)
    all(q -> (q.person,q.episode) == (first_question.person,first_question.episode),questions) ||
      throw(ArgumentError("Choose one recipient and episode to compare sources"))
    labels = [q.other == 0 ? "Outside" : names[q.other] for q in questions]
    title = "Possible sources for $(names[first_question.person]), episode $(first_question.episode)"
    subtitle = "Given $(reference.conditioning) ($(_history_probability(summary(reference).log_occurrence)))"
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
                                 color=colour(1),title=nothing,wrap=48,visits=nothing)
  table = comparison_table(results)
  if !isnothing(visits) && table.kind !== :time
    throw(ArgumentError("Mark tests on an infectious status curve for one person"))
  end
  methods = unique(string(result.estimator) for result in results)
  subtitle = string(table.subtitle,"  ·  ",join(methods," and ")," estimator")
  question_heading!(axis,something(title,table.title),subtitle,wrap)
  observations = isnothing(visits) ? nothing : visit_marks!(axis,visits,first(results).window)
  if table.kind === :time
    axis.xlabel[] = "Time"
    axis.ylabel[] = "Probability infectious"
    marks = scatterlines!(axis,table.x,table.probabilities;color,linewidth=2,markersize=9)
    probability_scale!(axis)
  else
    positions = collect(eachindex(table.labels))
    ticks = ["$(table.labels[i])   $(percentage(table.probabilities[i]))" for i in positions]
    axis.yticks[] = (positions,ticks)
    axis.xlabel[] = "Posterior probability"
    axis.ygridvisible[] = false
    marks = scatter!(axis,table.probabilities,positions;color,markersize=14)
    ylims!(axis,0.35,last(positions)+0.65)
    probability_scale!(axis;horizontal=true)
  end
  return (; axis, layers=(; marks,observations), series=table, answer=summary.(results))
end

function precision_subtitle(result)
  answer = summary(result)
  if result.selection.method === :particles
    return "Effective particles $(question_number(answer.effective_particles))  ·  " *
           "Effective lineages $(question_number(answer.effective_lineages))\n" *
           "Repeat independently to measure Monte Carlo error."
  end
  mcse = question_number(answer.mcse)
  occurrence = question_number(answer.occurrence_mcse)
  ess = question_number(answer.effective_samples)
  rhat = question_number(answer.rhat)
  text = "Monte Carlo error $mcse  ·  Error for occurrence $occurrence\n" *
         "Effective samples $ess  ·  Split R-hat $rhat"
  return isnothing(answer.diagnostic) ? text : text * "\n" * answer.diagnostic
end

function Pathogen.precisionplot!(axis::Axis,result::PosteriorResult;
                                 title=result.label,wrap=48,legend=true)
  rows = result.draws
  question_heading!(axis,title,precision_subtitle(result),wrap)
  if result.selection.method === :particles
    axis.xlabel[] = "Particle"
    axis.ylabel[] = "Posterior weight"
    # Repeated colours represent shared initial ancestry. Numeric particle
    # and ancestor IDs are available in the returned table.
    marks = barplot!(axis,rows.particle,rows.weight;color=colour.(rows.ancestor))
    probability_scale!(axis)
    return (; axis, layers=(; marks), series=rows, answer=summary(result))
  end
  axis.xlabel[] = "Completed sweep"
  axis.ylabel[] = result.estimator === :conditional ? "Conditional answer" :
                  isempty(result.units) ? "Realized answer" : uppercasefirst(result.units)
  shapes = (:circle,:rect,:utriangle,:diamond)
  styles = (:solid,:dash,:dot,:dashdot)
  marks = map(collect(groupby(rows,:chain))) do chain
    number = first(chain.chain)
    style = mod1(number,length(styles))
    # A NaN separates line segments across absent episodes. The point
    # markers preserve an isolated answer between two missing sweeps.
    scatterlines!(axis,chain.sweep,coalesce.(chain.value,NaN);color=colour(number),
                  marker=shapes[style],linestyle=styles[style],markersize=6,linewidth=1.3,
                  label="Chain $number")
  end
  result.outcome === :binary && probability_scale!(axis)
  if all(ismissing,rows.value)
    text!(axis,0.5,0.5;space=:relative,align=(:center,:center),text="No defined answers")
  elseif legend && 1 < length(marks) <= 4
    axislegend(axis;position=:rt,labelsize=11)
  end
  return (; axis, layers=(; marks), series=rows, answer=summary(result))
end

function Pathogen.precisionplot!(position::QuestionPosition,result::PosteriorResult;
                                 axis=(;),kwargs...)
  return Pathogen.precisionplot!(question_axis(position,axis),result;kwargs...)
end

function Pathogen.precisionplot(result::PosteriorResult;figure=(;),kwargs...)
  fig = Figure(;merge((size=(760,440),),figure)...)
  Pathogen.precisionplot!(fig[1,1],result;kwargs...)
  return fig
end
