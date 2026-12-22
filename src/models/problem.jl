# Records and path restrictions are fixed when comparing rival histories.
# A model supplies the observation law. The sampler never supplies one.
struct Evidence{D}
  data::D
  hidden::Vector{Int}
  constraints::Vector{EventWindow}
end

# A problem travels to a worker without a chain, its RNG or saved draws.
# The prior on risk groups and the clock is the only special representation
# for the original case-report interface.
struct _CoursePriors{S}
  risk_priors::RiskPriors{S}
  substitution_model::Union{Nothing,Type{<:NASM}}
  substitution_model_prior::Union{Nothing,Vector{UnivariateDistribution}}
end

struct InferenceProblem{M,R,D,P,B,I}
  model::M
  priors::R
  evidence::Evidence{D}
  parameters::P
  nmax::Int
  substitution_parameters::B
  observation_index::I
  target::GeneticTarget
end

const _ReportedCases = InferenceProblem{<:Any,<:_CoursePriors}

function Base.getproperty(p::InferenceProblem, k::Symbol)
  k === :law && return p.model.observations
  (k === :data || k === :hidden || k === :constraints) && return getfield(p.evidence, k)
  return getfield(p, k)
end
Base.propertynames(p::InferenceProblem, private::Bool=false) =
  (fieldnames(typeof(p))..., :law, :data, :hidden, :constraints)

function _problem_with(p::InferenceProblem; model=p.model, priors=p.priors,
                       evidence=p.evidence, parameters=p.parameters, target=p.target)
  return InferenceProblem(model, priors, evidence, parameters, p.nmax,
                          p.substitution_parameters, p.observation_index, target)
end

logtarget(problem::InferenceProblem, score::HistoryScore) = logtarget(problem.target, score)

function _with_target(problem::InferenceProblem, target::GeneticTarget)
  target === problem.target && return problem
  problem.model isa EpidemicModel{PhyloILM} ||
    throw(ArgumentError("A powered sequence likelihood requires a PhyloILM"))
  return _problem_with(problem; target=target)
end

_with_rate_cache(p::InferenceProblem) = _problem_with(p; model=_with_rate_cache(p.model))
