# These hues remain distinguishable with common forms of colour blindness.
# Pair colour with text and shape, especially for the two ends of a link.
const PALETTE = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#777777")
colour(i::Integer) = PALETTE[mod1(i, length(PALETTE))]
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
