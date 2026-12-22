# A proposal outside the support has zero posterior weight. Some versions
# of Distributions evaluate log(x) before checking this for InverseGamma.
_prior_logpdf(d, x) = Distributions.logpdf(d, x)
function _prior_logpdf(d::UnivariateDistribution, x::Real)
  Distributions.insupport(d, x) || return -Inf
  d isa InverseGamma && iszero(x) && return -Inf
  return Distributions.logpdf(d, x)
end

function _check_group(values,priors)
  _group_length(values) == _group_length(priors) && (values === nothing) == (priors === nothing) ||
    throw(DimensionMismatch("Supply one value per risk prior and use nothing for an absent group"))
end

function _check_substitution_count(sm,priors)
  length(propertynames(sm)) == length(priors) ||
    throw(DimensionMismatch("Expected one substitution value per prior"))
end

function logprior(params::RiskParameters{S}, priors::RiskPriors{S}) where S<:DiseaseStateSequence
  score = 0.0
  for (values, distributions) in zip(_risk_groups(params),_risk_groups(priors))
    _check_group(values,distributions)
    distributions === nothing && continue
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
  _check_substitution_count(sm,sm_priors)
  _supported_substitution(sm) || return -Inf
  lprior = 0.0
  for (key,prior) in zip(propertynames(sm),sm_priors)
    lprior += _prior_logpdf(prior,getproperty(sm,key))
    lprior == -Inf && break
  end
  return lprior
end
