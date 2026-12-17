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
mutable struct MCMC{S <: DiseaseStateSequence, M <: AbstractILM}
  event_observations::EventObservations{S, M}
  event_extents::EventExtents{S}
  population::Population
  starting_states::DiseaseStates
  risk_functions::RiskFunctions{S}
  risk_priors::RiskPriors{S}
  substitution_model::Union{Nothing, Type{<:NucleicAcidSubstitutionModel}}
  substitution_model_prior::Union{Nothing, Vector{UnivariateDistribution}}
  transmission_network_prior::Union{Nothing, TNPrior}
  markov_chains::Vector{MarkovChain{S, M}}

  function MCMC(
    obs::EventObservations{S, M},
    ee::EventExtents{S},
    pop::Population,
    states::DiseaseStates,
    rf::RiskFunctions{S},
    rp::RiskPriors{S};
    tnprior::Union{Nothing, TNPrior}=nothing) where {
    S <: DiseaseStateSequence,
    M <: _NonSequenceILM}
    if M == ILM && tnprior !== nothing
      throw(ArgumentError("A network prior requires a source-aware model"))
    end
    return new{S, M}(obs, ee, pop, states, rf, rp, nothing, nothing, tnprior, MarkovChain{S, M}[])
  end

  function MCMC(
    obs::EventObservations{S, M},
    ee::EventExtents{S},
    pop::Population,
    states::DiseaseStates,
    rf::RiskFunctions{S},
    rp::RiskPriors{S},
    sm::Type{N},
    smp::Vector{UnivariateDistribution};
    tnprior::Union{Nothing, TNPrior}=nothing) where {
    S <: DiseaseStateSequence,
    M <: PhyloILM,
    N <: NucleicAcidSubstitutionModel}
    return new{S, M}(obs, ee, pop, states, rf, rp, sm, smp, tnprior, MarkovChain{S, M}[])
  end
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

function TNDistribution(x::MCMC; burnin::Int64=0, thin::Int64=1)
  return TNDistribution([TNDistribution(y, burnin=burnin, thin=thin) for y in x.markov_chains])
end
