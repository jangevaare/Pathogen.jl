# A proposal outside the support has zero posterior weight. Some versions
# of Distributions evaluate log(x) before checking this for InverseGamma.
_prior_logpdf(d, x) = Distributions.logpdf(d, x)
function _prior_logpdf(d::UnivariateDistribution, x::Real)
  Distributions.insupport(d, x) || return -Inf
  d isa InverseGamma && iszero(x) && return -Inf
  return Distributions.logpdf(d, x)
end

function logprior(
  rparams::RiskParameters{S},
  rpriors::RiskPriors{S}) where {
  S <: DiseaseStateSequence}
  lprior = 0.0
  for i in 1:length(rpriors.sparks)
    lprior == -Inf && break
    lprior += _prior_logpdf(rpriors.sparks[i], rparams.sparks[i])
  end
  for i in 1:length(rpriors.susceptibility)
    lprior == -Inf && break
    lprior += _prior_logpdf(rpriors.susceptibility[i], rparams.susceptibility[i])
  end
  for i in 1:length(rpriors.infectivity)
    lprior == -Inf && break
    lprior += _prior_logpdf(rpriors.infectivity[i], rparams.infectivity[i])
  end
  for i in 1:length(rpriors.transmissibility)
    lprior == -Inf && break
    lprior += _prior_logpdf(rpriors.transmissibility[i], rparams.transmissibility[i])
  end
  if State_E ∈ S
    for i in 1:length(rpriors.latency)
      lprior == -Inf && break
      lprior += _prior_logpdf(rpriors.latency[i], rparams.latency[i])
    end
  end
  if State_R ∈ S
    for i in 1:length(rpriors.removal)
      lprior == -Inf && break
      lprior += _prior_logpdf(rpriors.removal[i], rparams.removal[i])
    end
  end
  return lprior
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
