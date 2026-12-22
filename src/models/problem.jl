# Records and path restrictions are fixed when comparing rival histories.
# A model supplies the observation law. The sampler never supplies one.
struct Evidence{D,A}
  data::D
  hidden::Vector{Int}
  constraints::Vector{EventWindow}
  alignment::A
end

function Base.getproperty(e::Evidence,k::Symbol)
  k === :samples && return e.alignment === nothing ? nothing : e.alignment.samples
  return getfield(e,k)
end
Base.propertynames(::Evidence, private::Bool=false) =
  (:data,:hidden,:constraints,:alignment,:samples)

# A problem travels to a worker without a chain, its RNG or saved draws.
# The prior on risk groups and the clock is the only special representation
# for the original case-report interface.
struct _CoursePriors{S}
  risk_priors::RiskPriors{S}
  substitution_model::Union{Nothing,Type{<:NASM}}
  substitution_model_prior::Union{Nothing,Vector{UnivariateDistribution}}
end

struct InferenceProblem{M,R,D,P,B,I}
  specification::M
  priors::R
  evidence::D
  parameters::P
  nmax::Int
  substitution_parameters::B
  observation_index::I
  target::GeneticTarget
  analysis_id::UInt128
end

# Copy this identifier with a checkpoint, including across processes.
# A newly specified analysis receives a new identity without consuming
# any of the streams used for simulation or sampling.
function InferenceProblem(model,priors,evidence,parameters,nmax,block,index,target)
  return InferenceProblem(model,priors,evidence,parameters,nmax,block,index,target,
                          rand(RandomDevice(),UInt128))
end

const _ReportedCases = InferenceProblem{<:Any,<:_CoursePriors}

function Base.getproperty(p::InferenceProblem, k::Symbol)
  # Computations receive a bound view. The fitted specification can
  # also be reused with other observations or for new simulations.
  k === :model && return _with_alignment(p.specification,p.evidence.alignment)
  k === :law && return p.specification.observations
  (k === :data || k === :hidden || k === :constraints) && return getfield(p.evidence, k)
  return getfield(p, k)
end
Base.propertynames(p::InferenceProblem, private::Bool=false) =
  (fieldnames(typeof(p))..., :model, :law, :data, :hidden, :constraints)

function _problem_with(p::InferenceProblem; model=p.specification, priors=p.priors,
                       evidence=p.evidence, parameters=p.parameters, target=p.target)
  return InferenceProblem(_with_alignment(model,nothing), priors, evidence, parameters, p.nmax,
                          p.substitution_parameters, p.observation_index, target, p.analysis_id)
end

logtarget(problem::InferenceProblem, score::HistoryScore) = logtarget(problem.target, score)

function _with_target(problem::InferenceProblem, target::GeneticTarget)
  target === problem.target && return problem
  problem.model isa EpidemicModel{PhyloILM} ||
    throw(ArgumentError("A powered sequence likelihood requires a PhyloILM"))
  return _problem_with(problem; target=target)
end

_with_rate_cache(p::InferenceProblem, caches=_FeatureCaches()) =
  _problem_with(p; model=_with_rate_cache(p.specification,caches))
