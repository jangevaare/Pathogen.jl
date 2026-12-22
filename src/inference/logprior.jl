# A proposal outside the support has zero posterior weight. Some versions
# of Distributions evaluate log(x) before checking this for InverseGamma.
_prior_logpdf(d, x) = Distributions.logpdf(d, x)
function _prior_logpdf(d::UnivariateDistribution, x::Real)
  Distributions.insupport(d, x) || return -Inf
  d isa InverseGamma && iszero(x) && return -Inf
  return Distributions.logpdf(d, x)
end

function logprior(params::RiskParameters{S}, priors::RiskPriors{S}) where S<:DiseaseStateSequence
  score = 0.0
  for (values, distributions) in zip(_risk_groups(params),_risk_groups(priors))
    n = _group_length(distributions)
    n == 0 && continue
    _group_length(values) >= n ||
      throw(DimensionMismatch("A risk parameter group has more priors than values"))
    for i in eachindex(distributions)
      score += _prior_logpdf(distributions[i],values[i])
      score == -Inf && return score
    end
  end
  return score
end

function logprior(
  sm::NucleicAcidSubstitutionModel,
  sm_priors::Vector{UnivariateDistribution})
  _supported_substitution(sm) || return -Inf
  lprior = 0.0
  for i in zip([getproperty(sm, θ) for θ in [propertynames(sm)...]], sm_priors)
    lprior += _prior_logpdf(i[2], i[1])
    lprior == -Inf && break
  end
  return lprior
end
