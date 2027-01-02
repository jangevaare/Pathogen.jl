# A proposal outside the support has zero posterior weight. Some versions
# of Distributions evaluate log(x) before checking this for InverseGamma.
_prior_logpdf(d, x) = Distributions.logpdf(d, x)
function _prior_logpdf(d::UnivariateDistribution, x::Real)
  Distributions.insupport(d, x) || return -Inf
  d isa InverseGamma && iszero(x) && return -Inf
  return Distributions.logpdf(d, x)
end

function _point_prior(d)
  d isa ContinuousUnivariateDistribution && return false
  return try
    lo,hi = minimum(d),maximum(d)
    isfinite(lo) && lo == hi
  catch err
    err isa MethodError || rethrow()
    false
  end
end
