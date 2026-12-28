# Keep the original sampling clock. In particular, the missing date of an
# episode that did not occur must break the line between two sampled dates.
const _ChainFit = Union{MCMC,TemperedMCMC}
const _TraceFit = Union{_ChainFit,PosteriorResult}
const _LogLabels = (posterior="Log posterior", epidemic="Epidemic log density",
                    source="Log probability of assigned sources",
                    observation="Log likelihood of recorded observations",
                    genetic="Sequence log likelihood", prior="Log prior")

# A panel may also be an axis in a larger figure. Keep the author's
# labels and styling there. Categorical rows still need their own ticks.
function _diagnostic_axis(panel,options)
  panel isa Axis || return Axis(panel;options...)
  for key in (:xlabel,:ylabel,:title,:subtitle)
    haskey(options,key) && isempty(getproperty(panel,key)[]) &&
      setproperty!(panel,key,options[key])
  end
  haskey(options,:yticks) && (panel.yticks = options.yticks)
  haskey(options,:yreversed) && (panel.yreversed = options.yreversed)
  return panel
end

function _trace_axis(panel, rows, values, title, ylabel; axis=(;), probability=false)
  options = merge((; title, titlealign=:left, xlabel="Completed sweep", ylabel),axis)
  ax = _diagnostic_axis(panel,options)
  chains = unique(rows.chain)
  styles = (:solid,:dash,:dot,:dashdot)
  symbols = (:circle,:rect,:utriangle,:diamond)
  for chain in chains
    keep = findall(==(chain),rows.chain)
    time = rows.sweep[keep]
    answer = Float64[ismissing(values[i]) ? NaN : values[i] for i in keep]
    style = mod1(chain,length(styles))
    lines!(ax,time,answer; color=colour(chain),linestyle=styles[style],
           linewidth=1.5,label="Chain $chain")
    # Mark isolated points even when a long trace would otherwise hide
    # all individual observations behind a solid band of markers.
    markers = [j for j in eachindex(time) if isfinite(answer[j]) &&
      (length(time) <= 80 || j == 1 || j == length(time) ||
       !isfinite(answer[j-1]) || !isfinite(answer[j+1]))]
    isempty(markers) || scatter!(ax,time[markers],answer[markers]; color=colour(chain),
                                 marker=symbols[style],markersize=7)
  end
  if all(ismissing,values)
    text!(ax,0.5,0.5;text="No defined answer in the selected draws",space=:relative,
          align=(:center,:center))
  end
  probability && ylims!(ax,-0.04,1.04)
  length(chains) > 1 && axislegend(ax;position=:rt,framevisible=false)
  return ax
end

function Pathogen.traceplot!(panel, result::PosteriorResult; occurrence=false,axis=(;))
  result.fit isa ParticleFit && throw(ArgumentError(
    "A particle population has no sweep order. Use precisionplot(result) to inspect weights and ancestry."))
  if occurrence
    return _trace_axis(panel,result.draws,Float64.(result.draws.defined),result.conditioning,
                       "Defined in this draw";axis,probability=true)
  end
  label = result.estimator === :conditional ? "Conditional mean" : "Draw value"
  isempty(result.units) || (label *= " ($(result.units))")
  return _trace_axis(panel,result.draws,result.draws.value,result.label,label;
                     axis,probability=result.outcome === :binary)
end

function Pathogen.traceplot!(panel,fit::_ChainFit,question::InferenceQuestion;
                             burnin=1,thin=1,kwargs...)
  result = posterior(fit,question;burnin,thin,distribution=false)
  return Pathogen.traceplot!(panel,result;kwargs...)
end

function Pathogen.traceplot!(panel, fit::_ChainFit; component=:posterior,burnin=1,thin=1,axis=(;))
  haskey(_LogLabels,component) || throw(ArgumentError(
    "Choose :posterior, :epidemic, :source, :observation, :genetic or :prior"))
  table = target_draws(fit;burnin,thin)
  label = _LogLabels[component]
  title = fit isa TemperedMCMC ? "$label in cold chains" : "$label by chain"
  return _trace_axis(panel,table,table[!,component],title,"Natural log units";axis)
end

function Pathogen.traceplot(data::_TraceFit,args...; size=(760,365),kwargs...)
  figure = Figure(;size)
  Pathogen.traceplot!(figure[1,1],data,args...;kwargs...)
  return figure
end

# Summarize changes of state, not just acceptance. A Gibbs update can
# legitimately return the same source, and a missing episode has no parent.
function _switch_panel(panel,fit,burnin,thin,axis)
  rows = transmission_diagnostics(fit;burnin,thin).chains
  labels = ["Chain $(r.chain)   ·   $(r.draws) draws" for r in eachrow(rows)]
  options = merge((title="What changed between consecutive saved outbreaks?",
    titlealign=:left,xlabel="Number of changes across all episodes",
    yticks=(rows.chain,labels)),axis)
  ax = _diagnostic_axis(panel,options)
  scatter!(ax,rows.parent_switches,rows.chain .+ 0.12; color=colour(1),marker=:circle,
           markersize=13,label="Source changed")
  scatter!(ax,rows.occurrence_switches,rows.chain .- 0.12; color=colour(2),marker=:diamond,
           markersize=14,label="Episode appeared or disappeared")
  ylims!(ax,0.5,nrow(rows)+1.2)
  axislegend(ax;position=:lt,framevisible=false)
  return ax
end

function _movement_panel(panel,fit,axis)
  rows = move_diagnostics(fit)
  isempty(rows) && throw(ArgumentError("Run at least one sweep with an active move before plotting movement"))
  labels = ["$(r.move)   ·   chain $(r.chain)" for r in eachrow(rows)]
  options = merge((title="How often did each move change the state?",titlealign=:left,
    xlabel="Fraction of attempts",yticks=(1:nrow(rows),labels),yreversed=true),axis)
  ax = _diagnostic_axis(panel,options)
  for (index,row) in enumerate(eachrow(rows))
    if row.attempts == 0
      text!(ax,0.,index;text="No attempts",align=(:left,:center))
    else
      fraction = row.changed / row.attempts
      lines!(ax,[0.,fraction],[index,index];color=(colour(row.chain),0.55),linewidth=2)
      scatter!(ax,[fraction],[index];color=colour(row.chain),markersize=11)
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
  options = merge((title="Exchange between neighbouring genetic powers",titlealign=:left,
    subtitle="$trips completed round trips across the full ladder, including unrecorded sweeps",
    xlabel="Fraction of proposed exchanges accepted",yticks=(1:nrow(rows),labels),
    yreversed=true),axis)
  ax = _diagnostic_axis(panel,options)
  for (index,row) in enumerate(eachrow(rows))
    if ismissing(row.rate)
      text!(ax,0.,index;text="No attempts",align=(:left,:center))
    else
      scatter!(ax,[row.rate],[index];color=colour(row.chain),marker=:diamond,markersize=13)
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

# The planner charges a shared calculation once per bundle and measures
# all questions on a common prefix. Read its recorded loss directly.
function _pilot_points(plan)
  report = plan.assessment
  rows = DataFrame(candidate=Int[],strategy=String[],seconds=Float64[],
                   error=Float64[],selected=Bool[])
  reasons = String[]
  if report === nothing || report.sampler === nothing
    text = report !== nothing && report.status === :inconclusive ?
           "The time budget ended before a complete comparison." :
           "No sampler comparison was requested."
    return rows,[text]
  end
  sampler = report.sampler
  for row in eachrow(sampler.skipped)
    push!(reasons,"$(row.strategy) excluded. $(row.reason)")
  end
  if isempty(sampler.comparisons)
    push!(reasons,"Only $(sampler.rounds) complete rounds. Too few batches to compare precision.")
    return rows,reasons
  end
  explanations = Dict(:flat=>"no movement",:insufficient=>"insufficient information",
                      :absent=>"no supported episode",:conflict=>"the chains disagree")
  for group in groupby(sampler.comparisons,:candidate)
    id = first(group.candidate)
    strategy = String(first(group.strategy))
    failure = findfirst(x -> !isfinite(x),group.loss)
    if failure !== nothing
      reason = get(explanations,group.trace[failure],"inconclusive")
      push!(reasons,"$id · $strategy. $(group.question[failure])  $reason.")
    else
      cost = first(group.seconds)
      push!(rows,(id,strategy,cost,sqrt(maximum(group.loss)/cost),sampler.selected === id))
    end
  end
  return rows,reasons
end

function Pathogen.pilotplot!(panel,plan::SamplingPlan;axis=(;))
  points,reasons = _pilot_points(plan)
  title = if isempty(points)
    "No ranking available"
  else
    "How much time did each strategy need for this precision?"
  end
  subtitle = isempty(reasons) ? "Lower error and shorter elapsed time are better." : join(reasons,"\n")
  options = merge((;title,subtitle,titlealign=:left,subtitlesize=12,
                   xlabel="Measured seconds across all chains",ylabel="Largest scaled Monte Carlo error"),axis)
  ax = _diagnostic_axis(panel,options)
  if isempty(points)
    hidedecorations!(ax)
    hidespines!(ax)
    text!(ax,0.5,0.5;space=:relative,align=(:center,:center),
          text="Retained schedule   ·   $(plan.strategy)")
    return ax
  end
  for point in eachrow(points)
    marker = point.selected ? :star5 : :circle
    label = "$(point.candidate) · $(point.strategy)" * (point.selected ? "  (selected)" : "")
    scatter!(ax,[point.seconds],[point.error];color=colour(point.candidate),marker,
             markersize=point.selected ? 20 : 12,label)
  end
  axislegend(ax;framevisible=false,position=:rt)
  return ax
end

function Pathogen.pilotplot(plan::SamplingPlan;size=(790,430),kwargs...)
  figure = Figure(;size)
  Pathogen.pilotplot!(figure[1,1],plan;kwargs...)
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
  options = merge((;title,titlealign=:left,xlabel=check.label,ylabel="Number of replicates",
       subtitle="$(length(replicates)) replicates   ·   observed $(check.observed)"),axis)
  ax = _diagnostic_axis(panel,options)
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
  base = Pathogen._analysis_fit(fit)
  return Pathogen.predictiveplot!(panel,HistoryObservations(base.model,base.problem.data),replicates;kwargs...)
end

function Pathogen.predictiveplot(input,replicates;size=(700,360),kwargs...)
  figure = Figure(;size)
  Pathogen.predictiveplot!(figure[1,1],input,replicates;kwargs...)
  return figure
end
