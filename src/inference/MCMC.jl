"""
    MCMC(observations, extents, population, [initial,] risk_functions, priors; tnprior=nothing)
    MCMC(observations, extents, population, [initial,] risk_functions, priors,
         substitution_model, substitution_priors; tnprior=nothing)

Fit a one-pass course with fixed case occurrence and hard date bounds.
[`EventObservations`](@ref) determines the model. The first finite jump
is conditioned on the total hazard, and replay ends at the final jump.
Initial states default to susceptible. Use a fixed-window `EpidemicModel`
to include survival through a specified endpoint or infer hidden paths.
"""
struct MCMC{S,M<:AbstractILM,P,C}
  problem::P
  markov_chains::Vector{C}
  plan::Union{Nothing,SamplingPlan}
end

# Workers receive the scientific inputs alone. The analysis plan and
# pilot summaries stay with the result returned to the analyst.
MCMC{S,M,P,C}(p::P, chains::Vector{C}) where {S,M,P,C} = MCMC{S,M,P,C}(p,chains,nothing)
_empty_fit(fit::MCMC) = typeof(fit)(fit.problem,similar(fit.markov_chains,0))

function _fit(::Type{S}, ::Type{M}, problem::P, ::Type{C}) where {S,M,P,C}
  return MCMC{S,M,P,C}(problem, C[])
end

function Base.getproperty(fit::MCMC, name::Symbol)
  name === :model && return fit.problem.specification
  name === :evidence && return fit.problem.evidence
  return getfield(fit, name)
end
Base.propertynames(::MCMC, private::Bool=false) = (:problem, :markov_chains, :plan, :model, :evidence)

function Base.getproperty(fit::MCMC{S}, name::Symbol) where S<:DiseaseStateSequence
  name === :problem && return getfield(fit, :problem)
  name === :markov_chains && return getfield(fit, :markov_chains)
  name === :plan && return getfield(fit, :plan)
  p = fit.problem
  name === :model && return p.specification
  name === :evidence && return p.evidence
  name === :event_observations && return p.data
  name === :event_extents && return p.law
  name === :population && return p.specification.population
  name === :starting_states && return p.specification.initial
  name === :risk_functions && return _risk_functions(p.specification)
  name === :transmission_network_prior && return p.specification.tnprior
  return getfield(p.priors, name)
end
Base.propertynames(fit::MCMC{S}, private::Bool=false) where S<:DiseaseStateSequence =
  (:problem, :markov_chains, :plan, :model, :evidence, :event_observations, :event_extents,
   :population, :starting_states, :risk_functions, :transmission_network_prior,
   fieldnames(typeof(fit.problem.priors))...)

_course_clock(p) = p.substitution

function _case_fit(obs::EventObservations{S,M}, ee, pop, states, rf, rp, sm, smp, tnprior) where {S,M}
  n = individuals(pop)
  length(obs.infection) == n || throw(DimensionMismatch("Expected a report row for each person"))
  _check_network_prior(tnprior, n)
  genetics = M === PhyloILM ? GeneticData(_course_clock; root=:legacy) : nothing
  m = _one_pass_model(M, pop, states, rf, tnprior, genetics, ee)
  alignment = M === PhyloILM ? _Alignment(_legacy_samples(obs)) : nothing
  evidence = Evidence(obs, collect(1:n), EventWindow[], alignment)
  priors = _CoursePriors(rp, sm, smp)
  problem = InferenceProblem(m, priors, evidence, nothing, typemax(Int), (), nothing, GeneticTarget())
  return _fit(S, M, problem, MarkovChain{S,M})
end

"""
    MCMC(fit; event_observations, event_extents, risk_functions, risk_priors,
         substitution_model_prior, tnprior)

Create an unstarted one-pass fit with the requested inputs replaced.
The original chains keep the assumptions used to score them. Treat the
population, records, parameter priors and other model inputs as read-only.
"""
function MCMC(fit::MCMC{S,M}; event_observations=fit.event_observations,
              event_extents=fit.event_extents, risk_functions=fit.risk_functions,
              risk_priors=fit.risk_priors, substitution_model_prior=fit.substitution_model_prior,
              tnprior=fit.transmission_network_prior) where {S<:DiseaseStateSequence,M}
  event_observations isa EventObservations{S,M} ||
    throw(ArgumentError("Use the full constructor to change the disease course or model family"))
  M === PhyloILM || substitution_model_prior === nothing ||
    throw(ArgumentError("Only a PhyloILM has substitution parameters"))
  genetics = M === PhyloILM ? (fit.substitution_model, substitution_model_prior) : ()
  return MCMC(event_observations, event_extents, fit.population, fit.starting_states,
              risk_functions, risk_priors, genetics...; tnprior=tnprior)
end

function MCMC(obs::EventObservations{S,M}, ee::EventExtents{S}, pop::Population,
              states::DiseaseStates, rf::RiskFunctions{S}, rp::RiskPriors{S};
              tnprior::Union{Nothing,TNPrior}=nothing) where {S<:DiseaseStateSequence,M<:_NonSequenceILM}
  M === ILM && tnprior !== nothing && throw(ArgumentError("A network prior requires a source-aware model"))
  return _case_fit(obs, ee, pop, states, rf, rp, nothing, nothing, tnprior)
end

function MCMC(obs::EventObservations{S,PhyloILM}, ee::EventExtents{S}, pop::Population,
              states::DiseaseStates, rf::RiskFunctions{S}, rp::RiskPriors{S},
              sm::Type{<:NASM}, smp::Vector{UnivariateDistribution};
              tnprior::Union{Nothing,TNPrior}=nothing) where S<:DiseaseStateSequence
  return _case_fit(obs, ee, pop, states, rf, rp, sm, smp, tnprior)
end

function MCMC(
  obs::EventObservations{S, M},
  ee::EventExtents{S},
  pop::Population,
  rf::RiskFunctions{S},
  rp::RiskPriors{S};
  tnprior::Union{Nothing, TNPrior}=nothing) where {
  S <: DiseaseStateSequence,
  M <: _NonSequenceILM}
  return MCMC(obs, ee, pop, fill(State_S, individuals(pop)), rf, rp, tnprior=tnprior)
end

function MCMC(
  obs::EventObservations{S, M},
  ee::EventExtents{S},
  pop::Population,
  rf::RiskFunctions{S},
  rp::RiskPriors{S},
  sm::Type{N},
  smp::Vector{UnivariateDistribution};
  tnprior::Union{Nothing, TNPrior}=nothing) where {
  S <: DiseaseStateSequence,
  M <: PhyloILM,
  N <: NucleicAcidSubstitutionModel}
  return MCMC(obs, ee, pop, fill(State_S, individuals(pop)), rf, rp, sm, smp, tnprior=tnprior)
end

function Base.show(io::IO, x::MCMC{S, M}) where {
                   S <: DiseaseStateSequence,
                   M <: AbstractILM}
  return print(io, "$S $M MCMC with $(length(x.markov_chains)) Markov chains")
end

function TNDistribution(x::MCMC{<:DiseaseStateSequence}; burnin::Int64=0, thin::Int64=1)
  return TNDistribution([TNDistribution(y, burnin=burnin, thin=thin) for y in x.markov_chains])
end
