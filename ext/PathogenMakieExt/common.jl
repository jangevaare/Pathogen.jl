# Okabe–Ito colours with grey in place of low-contrast yellow on white.
# Pair colour with labels, line styles and the fill or outline of a circle.
const PALETTE = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#777777")
colour(i::Integer) = PALETTE[mod1(i, length(PALETTE))]
_circles!(ax, args...; options...) = scatter!(ax, args...; marker=:circle, options...)
percentage(p) = ismissing(p) ? "undefined" : string(round(100p; digits=1), "%")

_study_fit(source::MCMC) = source
_study_fit(source::TemperedMCMC) = source.cold
_study_fit(source::ParticleFit) = source.fit
_study_fit(result::PosteriorResult) = _study_fit(result.fit)
_study_fit(examples::RealizationSet) = _study_fit(examples.result.fit)

function _history_probability(logmass)
  # A rounded 0.0% would hide the difference between a rare event and
  # an impossible one. Keep the log probability for very small groups.
  return isfinite(logmass) && logmass < log(0.0005) ?
    "log probability $(question_number(logmass))" : percentage(exp(logmass))
end

# Keep the author's own titles and labels when adding marks to an existing
# axis. Explicit axis options take precedence on either kind of panel.
function _plot_axis(panel, options; axis=(;))
  if panel isa Axis
    for (name, value) in pairs(options)
      if name in (:title,:subtitle,:xlabel,:ylabel) && !isempty(getproperty(panel,name)[])
        continue
      end
      setproperty!(panel,name,value)
    end
    for (name,value) in pairs(axis)
      setproperty!(panel,name,value)
    end
    return panel
  end
  defaults = (titlealign=:left, titlesize=18, subtitlesize=13, subtitlegap=5, titlegap=13,
              xlabelsize=14, ylabelsize=14, xticklabelsize=13, yticklabelsize=13)
  ax = Axis(panel; merge(defaults,options,axis)...)
  hidespines!(ax,:t,:r)
  return ax
end

function _link_description(example)
  example.provenance === :augmented && return "Sources added for this example"
  example.provenance === :unavailable && return "No assigned sources"
  return "Retained sources"
end

function _illustrative(result)
  result.selection.method !== :particles && all(iszero,result.draws.sweep)
end
