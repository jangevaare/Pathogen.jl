# Keep the original sampling clock. In particular, the missing date of an
# episode that did not occur must break the line between two sampled dates.
const _ChainFit = Union{MCMC,TemperedMCMC}
const _TraceFit = Union{_ChainFit,PosteriorResult}
const _LogLabels = (posterior="Log posterior", epidemic="Epidemic log density",
                    source="Log probability of assigned sources",
                    observation="Log likelihood of recorded observations",
                    genetic="Sequence log likelihood", prior="Log prior")

# A missing episode contributes neither a zero nor a new observation.
# Keep its gap in the line, and resume the same chain mean afterwards.
function _running_means!(values)
  n, average = 0, 0.0
  for j in eachindex(values)
    isfinite(values[j]) || continue
    n += 1
    average += (values[j]-average)/n
    values[j] = average
  end
  return values
end

# A running mean can finish anywhere on the y-axis. Reserve a row for
# the chain key, leaving a caller-supplied Axis in its original layout.
function _trace_panel(draw,panel,rows,legend)
  if !legend || panel isa Axis || !hasproperty(rows,:chain) || allequal(rows.chain)
    return draw(panel,legend)
  end
  layout = GridLayout(panel)
  result = draw(layout[1,1],false)
  ax = result isa Axis ? result : result.axis
  Legend(layout[2,1],ax;orientation=:horizontal,framevisible=false,
         nbanks=cld(length(unique(rows.chain)),4),labelsize=12,tellwidth=false)
  return result
end

function _trace_marks!(ax,rows,values; probability=false,legend=true,running=false)
  chains = unique(rows.chain)
  styles = (:solid,:dash,:dot,:dashdot)
  marks = map(chains) do chain
    keep = findall(==(chain),rows.chain)
    time = rows.sweep[keep]
    answer = Float64[ismissing(values[i]) ? NaN : values[i] for i in keep]
    running && _running_means!(answer)
    style = mod1(chain,length(styles))
    line = lines!(ax,time,answer; color=colour(chain),linestyle=styles[style],
                  linewidth=1.5,label="Chain $chain")
    # Even a single answer between two missing sweeps must remain visible.
    markers = [j for j in eachindex(time) if isfinite(answer[j]) &&
      (length(time) <= 80 || j == 1 || j == length(time) ||
       !isfinite(answer[j-1]) || !isfinite(answer[j+1]))]
    isempty(markers) || _circles!(ax,time[markers],answer[markers]; color=colour(chain),
                                 markersize=7)
    line
  end
  if all(ismissing,values)
    text!(ax,0.5,0.5;text="No defined answer in the selected draws",space=:relative,
          align=(:center,:center))
  end
  if probability
    ax.yticks[] = PROBABILITY_TICKS
    ylims!(ax,-0.04,1.04)
  end
  if legend && length(chains) > 1
    axislegend(ax;position=:rt,nbanks=cld(length(chains),4),labelsize=11)
  end
  return (;marks)
end

function _trace_label(result)
  label = result.estimator === :conditional ? "Conditional mean" : "Draw value"
  isempty(result.units) || (label *= " ($(result.units))")
  return question_lines(label,30)
end

function _precision_subtitle(result)
  answer = summary(result)
  if result.selection.method === :particles
    return "Defined answers  ·  $(_history_probability(answer.log_occurrence)) of total weight\n" *
           "Effective particles $(question_number(answer.effective_particles))  ·  " *
           "Effective lineages $(question_number(answer.effective_lineages))\n" * answer.diagnostic
  end
  if _illustrative(result)
    return "$(answer.draws) illustrative histories at sweep zero. No production sweeps to assess."
  end
  mcse = question_number(answer.mcse)
  ess = answer.effective_samples
  ess = !ismissing(ess) && 1 <= ess < typemax(Int) ? string(round(Int,ess)) : question_number(ess)
  rhat = ismissing(answer.rhat) ? "unavailable" : string(round(answer.rhat;digits=5))
  text = "Monte Carlo standard error $mcse"
  if !isequal(answer.occurrence_mcse,0.)
    text *= "  ·  For occurrence $(question_number(answer.occurrence_mcse))"
  end
  text *= "\nESS for the mean $ess  ·  Split R-hat $rhat"
  return isnothing(answer.diagnostic) ? text : text * "\n" * answer.diagnostic
end

# Rank the two sets independently. A resampled particle can have the
# same weight as every other particle and still share its ancestor.
function _concentration_marks!(ax,rows,legend)
  weights = rows.conditional_weight
  n = length(weights)
  grouped = combine(groupby(rows,:ancestor),:conditional_weight => sum => :weight).weight
  append!(grouped,zeros(n-length(grouped)))
  cumulative(w) = [0.; cumsum(sort(w;rev=true))]
  ax.xlabel[] = "Number included, largest weights first"
  ax.ylabel[] = "Cumulative share of weight"
  marks = lines!(ax,0:n,cumulative(weights);color=colour(1),linewidth=2.5,label="Particles")
  lineages = lines!(ax,0:n,cumulative(grouped);color=colour(2),linewidth=2.5,
                    linestyle=:dash,label="Initial lineages")
  ax.yticks[] = PROBABILITY_TICKS
  xlims!(ax,0,n)
  ylims!(ax,0,1.03)
  legend && axislegend(ax;position=:rb,framevisible=false,labelsize=12)
  return (;marks,lineages)
end

function _particle_marks!(ax,rows,legend)
  if nrow(rows) > 32 && any(>(0),rows.conditional_weight)
    return _concentration_marks!(ax,rows,legend)
  end
  ax.xlabel[] = "Particle and initial ancestor"
  ax.ylabel[] = "Weight given a defined answer"
  # Show ancestry explicitly, since unrelated lineages can share a colour.
  # Space labels out for large populations, even when many weights tie.
  indices = nrow(rows) <= 10 ? eachindex(rows.particle) :
            round.(Int,range(1,nrow(rows);length=6))
  labels = ["$(rows.particle[i])\nfrom $(rows.ancestor[i])" for i in indices]
  ax.xticks[] = (rows.particle[indices],labels)
  marks = barplot!(ax,rows.particle,rows.conditional_weight;color=colour.(rows.ancestor),width=0.9)
  if nrow(rows) <= 10
    probability_scale!(ax)
    for row in eachrow(rows)
      p = row.conditional_weight
      label = row.defined ? _history_probability(row.conditional_logweight) : "Excluded"
      text!(ax,row.particle,p;text=label,fontsize=12,align=(:center,p > 0.92 ? :top : :bottom),
            offset=(0,p > 0.92 ? -4 : 4))
    end
  end
  return (;marks)
end

function Pathogen.precisionplot!(axis::Axis,result::PosteriorResult;
                                 title=result.label,wrap=48,legend=true,running::Bool=false)
  running && result.selection.method === :particles &&
    throw(ArgumentError("Running estimates require ordered draws from chains."))
  rows = result.draws
  question_heading!(axis,title,_precision_subtitle(result),wrap)
  layers = if result.selection.method === :particles
    _particle_marks!(axis,rows,legend)
  else
    axis.xlabel[] = "Completed sweep"
    axis.ylabel[] = running ? "Running mean" : _trace_label(result)
    _trace_marks!(axis,rows,rows.value;legend,running,probability=result.outcome === :binary)
  end
  return (; axis,layers,series=rows,answer=summary(result))
end

function Pathogen.precisionplot!(position::QuestionPosition,result::PosteriorResult;
                                 axis=(;),legend=true,kwargs...)
  return _trace_panel(position,result.draws,legend) do slot,inside
    Pathogen.precisionplot!(question_axis(slot,axis),result;legend=inside,kwargs...)
  end
end

function Pathogen.precisionplot(result::PosteriorResult;figure=(;),kwargs...)
  fig = Figure(;merge((size=(760,440),),figure)...)
  Pathogen.precisionplot!(fig[1,1],result;kwargs...)
  return fig
end

function Pathogen.traceplot!(panel, result::PosteriorResult; occurrence=false,axis=(;),legend=true)
  result.fit isa ParticleFit && throw(ArgumentError(
    "A particle population has no sweep order. Use precisionplot(result) to inspect weights and ancestry."))
  title = occurrence ? result.conditioning : result.label
  ylabel = occurrence ? "Defined in this draw" : _trace_label(result)
  values = occurrence ? Float64.(result.draws.defined) : result.draws.value
  subtitle = _illustrative(result) ? "Illustrative histories at sweep zero" : ""
  return _trace_panel(panel,result.draws,legend) do slot,inside
    ax = _plot_axis(slot,(;title=question_lines(title,50),subtitle,xlabel="Completed sweep",ylabel);axis)
    _trace_marks!(ax,result.draws,values;legend=inside,probability=occurrence || result.outcome === :binary)
    return ax
  end
end

function Pathogen.traceplot!(panel,fit::_ChainFit,question::InferenceQuestion;
                             burnin=1,thin=1,kwargs...)
  result = posterior(fit,question;burnin,thin,distribution=false)
  return Pathogen.traceplot!(panel,result;kwargs...)
end

function Pathogen.traceplot!(panel, fit::_ChainFit; component=:posterior,burnin=1,thin=1,axis=(;),legend=true)
  haskey(_LogLabels,component) || throw(ArgumentError(
    "Choose :posterior, :epidemic, :source, :observation, :genetic or :prior"))
  table = target_draws(fit;burnin,thin)
  label = _LogLabels[component]
  title = fit isa TemperedMCMC ? "$label in cold chains" : "$label by chain"
  return _trace_panel(panel,table,legend) do slot,inside
    ax = _plot_axis(slot,(;title,xlabel="Completed sweep",ylabel="Natural log units");axis)
    _trace_marks!(ax,table,table[!,component];legend=inside)
    return ax
  end
end

function Pathogen.traceplot(data::_TraceFit,args...; size=(760,365),kwargs...)
  figure = Figure(;size)
  Pathogen.traceplot!(figure[1,1],data,args...;kwargs...)
  return figure
end

# Summarize changes of state, not just acceptance. A Gibbs update can
# legitimately return the same source, and a missing episode has no parent.
function _switch_panel(panel,fit,burnin,thin,axis)
  # The panel only needs chain totals. Skip the pair and shared-parent
  # comparisons, which can dominate a full-roster rendering.
  rows = transmission_diagnostics(fit;burnin,thin,max_cases=0).chains
  labels = ["Chain $(r.chain)   ·   $(r.draws) draws" for r in eachrow(rows)]
  options = (title="What changed between consecutive saved outbreaks?",
    titlealign=:left,xlabel="Number of changes across all episodes",
    yticks=(rows.chain,labels))
  ax = _plot_axis(panel,options;axis)
  _circles!(ax,rows.parent_switches,rows.chain .+ 0.12; color=colour(1),
           markersize=13,label="Source changed")
  _circles!(ax,rows.occurrence_switches,rows.chain .- 0.12; color=:white,
           strokecolor=colour(2),strokewidth=2,markersize=12,label="Episode appeared or disappeared")
  ylims!(ax,0.5,nrow(rows)+1.2)
  axislegend(ax;position=:lt,framevisible=false)
  return ax
end

function _movement_panel(panel,fit,axis)
  rows = move_diagnostics(fit)
  isempty(rows) && throw(ArgumentError("Run at least one sweep with an active move before plotting movement"))
  labels = ["$(r.move)   ·   chain $(r.chain)" for r in eachrow(rows)]
  options = (title="How often did each move change the state?",titlealign=:left,
    xlabel="Fraction of attempts",yticks=(1:nrow(rows),labels),yreversed=true)
  ax = _plot_axis(panel,options;axis)
  for (index,row) in enumerate(eachrow(rows))
    if row.attempts == 0
      text!(ax,0.,index;text="No attempts",align=(:left,:center))
    else
      fraction = row.changed / row.attempts
      lines!(ax,[0.,fraction],[index,index];color=(colour(row.chain),0.55),linewidth=2)
      _circles!(ax,[fraction],[index];color=colour(row.chain),markersize=11)
    end
  end
  xlims!(ax,-0.02,1.02)
  ylims!(ax,0.4,nrow(rows)+0.6)
  return ax
end

function _exchange_panel(panel,run,axis)
  run isa TemperedMCMC || throw(ArgumentError("Temperature exchanges require a tempered run"))
  diagnostics = tempering_diagnostics(run)
  rows = diagnostics.exchanges
  labels = ["Chain $(r.chain)   ·   $(r.left) ↔ $(r.right)" for r in eachrow(rows)]
  trips = sum(diagnostics.visits.round_trips)
  options = (title="Exchange between neighbouring genetic powers",titlealign=:left,
    subtitle="$trips completed round trips across the full ladder, including unrecorded sweeps",
    xlabel="Fraction of proposed exchanges accepted",yticks=(1:nrow(rows),labels),
    yreversed=true)
  ax = _plot_axis(panel,options;axis)
  for (index,row) in enumerate(eachrow(rows))
    if ismissing(row.rate)
      text!(ax,0.,index;text="No attempts",align=(:left,:center))
    else
      _circles!(ax,[row.rate],[index];color=colour(row.chain),markersize=13)
      text!(ax,row.rate,index;text="$(row.accepted) / $(row.attempts)",
            align=(row.rate > 0.8 ? :right : :left,:center),
            offset=(row.rate > 0.8 ? -10 : 10,0),fontsize=12)
    end
  end
  xlims!(ax,-0.02,1.02)
  ylims!(ax,0.4,nrow(rows)+0.6)
  return ax
end

function Pathogen.diagnosticplot!(panel,fit::_ChainFit;
    kind=fit isa TemperedMCMC ? :exchanges : :moves,burnin=1,thin=1,axis=(;))
  kind === :exchanges && return _exchange_panel(panel,fit,axis)
  chains = fit isa TemperedMCMC ? fit.cold : fit
  kind === :parents && return _switch_panel(panel,chains,burnin,thin,axis)
  kind === :moves && return _movement_panel(panel,chains,axis)
  throw(ArgumentError("Choose :moves, :parents or :exchanges"))
end

function Pathogen.diagnosticplot(fit::_ChainFit;size=(780,390),kwargs...)
  figure = Figure(;size)
  Pathogen.diagnosticplot!(figure[1,1],fit;kwargs...)
  return figure
end

# A posterior predictive replicate has already selected a weighted draw
# and generated measurements in core. Count the same events on both sides.
function _predictive_values(records,replicates,statistic,label)
  isempty(replicates) && throw(ArgumentError("Generate at least one replicate with posterior_predictive"))
  outbreak = first(replicates).outbreak
  all(r -> r.outbreak === outbreak,replicates) ||
    throw(ArgumentError("Plot repeated measurements and new outbreaks separately"))
  if statistic === nothing
    if records.law isa VisitSchedule
      statistic = data -> count(isequal(true),data)
      label = something(label,"Positive tests")
    elseif records.law isa DelayedReports
      statistic = length
      label = something(label,"Reports received")
    else
      throw(ArgumentError("Supply a statistic and label for this observation law"))
    end
  end
  function measure(data)
    value = statistic(data)
    value isa Real && isfinite(value) ||
      throw(ArgumentError("The observation statistic must be a finite number for each replicate"))
    return Float64(value)
  end
  return (observed=measure(records.data),simulated=[measure(r.observations.data) for r in replicates],
          outbreak=outbreak,label=something(label,"Observation statistic"))
end

function Pathogen.predictiveplot!(panel, records::HistoryObservations, replicates;
                                  statistic=nothing,label=nothing,axis=(;))
  check = _predictive_values(records,replicates,statistic,label)
  title = check.outbreak === :new ? "New outbreaks under the fitted model" :
                                    "Repeated measurements of the same outbreak"
  discrete = all(==(first(check.simulated)),check.simulated) ||
             (all(isinteger,check.simulated) && length(unique(check.simulated)) <= 40)
  options = (;title,titlealign=:left,xlabel=check.label,ylabel="Number of replicates",
       subtitle="$(length(replicates)) replicates   ·   observed $(check.observed)")
  ax = _plot_axis(panel,options;axis)
  if discrete
    outcomes = sort(unique(check.simulated))
    barplot!(ax,outcomes,[count(==(x),check.simulated) for x in outcomes];
             width=0.75,color=(colour(1),0.72))
    ticks = sort(unique([outcomes;check.observed]))
    length(ticks) <= 12 && (ax.xticks = ticks)
  else
    hist!(ax,check.simulated;bins=clamp(ceil(Int,sqrt(length(replicates))),3,35),
          color=(colour(1),0.72))
  end
  vlines!(ax,[check.observed];linestyle=:dash,linewidth=3,color=colour(2),label="Observed")
  axislegend(ax;position=:rt,framevisible=false)
  return ax
end

function Pathogen.predictiveplot!(panel,fit::Union{_ChainFit,ParticleFit},replicates;kwargs...)
  base = _study_fit(fit)
  return Pathogen.predictiveplot!(panel,HistoryObservations(base.model,base.problem.data),replicates;kwargs...)
end

function Pathogen.predictiveplot(input,replicates;size=(700,360),kwargs...)
  figure = Figure(;size)
  Pathogen.predictiveplot!(figure[1,1],input,replicates;kwargs...)
  return figure
end
