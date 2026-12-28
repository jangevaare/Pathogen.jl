"""
    MCMC(problem::InferenceProblem)

Create a fit for explicit initialization and continuation. For a complete
analysis use [`infer`](@ref). Each chain retains its own random stream,
current state, proposal settings and saved draws.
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

