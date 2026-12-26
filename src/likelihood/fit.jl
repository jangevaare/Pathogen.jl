# Fit-level replay checks the same component scores for both storage
# formats. A case series has no fixed observation horizon, so use its
# first and last events. A fixed window must match the supplied model.
_draw_model(fit::MCMC, h) = fit.problem.model
_draw_model(fit::MCMC{<:DiseaseStateSequence}, h) = _model_with(fit.problem.model; window=h.window)

function _parameter_prior(p, priors::_CoursePriors)
  prior = logprior(p.risk, priors.risk_priors)
  if priors.substitution_model !== nothing
    prior += logprior(p.substitution, priors.substitution_model_prior)
  end
  return prior
end

# Fixed inputs belong to the receiving fit, even when a draw originated
# elsewhere. Read only the estimated parameters in the fit's prior order.
function _fit_parameters(prob::InferenceProblem, d::Union{HistoryDraw,EpidemicState})
  isempty(prob.priors) && return prob.parameters
  for key in keys(prob.priors)
    haskey(d.parameters, key) || throw(ArgumentError("Draw is missing estimated parameter $key"))
  end
  x = _parameter_vector(d.parameters, prob.priors)
  return _parameters_from_vector(prob.parameters, prob.priors, x)
end

# One-pass priors determine the course, the callback argument layout
# and the substitution family. A finite prior density alone cannot
# distinguish two clocks with the same number of parameters.
function _fit_parameters(prob::_ReportedCases, d::Union{HistoryDraw,EpidemicState})
  return _case_parameters(prob.priors,d.parameters)
end

function _case_parameters(priors::_CoursePriors{S},p) where S
  p isa NamedTuple && haskey(p,:risk) && p.risk isa RiskParameters{S} ||
    throw(ArgumentError("Specify the risk parameters for this course"))
  sm = haskey(p,:substitution) ? p.substitution : nothing
  family = priors.substitution_model
  (family === nothing ? sm === nothing : sm isa family) ||
    throw(ArgumentError("The substitution model must match the fit"))
  for (values,group) in zip(_risk_groups(p.risk), _risk_groups(priors.risk_priors))
    _check_group(values,group)
  end
  if family !== nothing
    _check_substitution_count(sm,priors.substitution_model_prior)
    _check_frequency_priors(family,priors.substitution_model_prior)
  end
  rp = all(x -> x === nothing || x isa Vector{Float64}, _risk_groups(p.risk)) ?
       p.risk : _like(p.risk,convert(Vector{Float64},p.risk))
  return (risk=rp,substitution=sm)
end

"""
    replay(fit::MCMC, state::EpidemicState; workspace=nothing)
    replay(fit::MCMC, draw::HistoryDraw; workspace=nothing)

Independently replay a saved history with the fit's model, data, priors
and fixed parameters. Only parameters with priors come from the draw.
Use model-level replay to specify other fixed inputs.
"""
replay(fit::MCMC, d::HistoryDraw; kwargs...) = replay(fit, d.state; kwargs...)

function _fit_support(fit, h)
  prob = fit.problem
  h isa History || throw(ArgumentError("Supply a completed history for replay"))
  if prob isa _ReportedCases
    h.initial == fit.model.initial || return HistoryScore(-Inf, 0, 0, 0, 0)
    return nothing
  end
  # Windows and jump limits index the history by the fit's roster.
  individuals(h) == length(fit.model.initial) ||
    throw(ArgumentError("History and model need the same roster"))
  if !_allowed_path(prob, h) || !_same_fixed_paths(fit, h)
    return HistoryScore(0, 0, 0, -Inf, 0)
  end
  return nothing
end

function replay(fit::MCMC, s::EpidemicState; workspace=nothing, incremental::Bool=false)
  prob, h = fit.problem, s.history
  unsupported = _fit_support(fit,h)
  unsupported === nothing || return unsupported
  return replay(_draw_model(fit, h), h, _fit_parameters(prob, s);
                law=prob.law, data=prob.data, priors=prob.priors, sources=_state_links(s,h),
                workspace=workspace, incremental=incremental)
end

"""
    logtarget(fit, state; integrate_sources=nothing, max_assignments=64,
              target=GeneticTarget())

Recompute the log density of a state or saved draw. To sum over all
incoming parents in a TNILM or PhyloILM, use `integrate_sources=:all`.
To integrate selected parents, supply a tuple or vector of child
[`EpisodeID`](@ref)s from this history. Retain every unselected link.
The supplied values of integrated parents are ignored and can be omitted.
All dates, parameters, observations and other assignments stay fixed.

For a TNILM, normalized parent probabilities sum to one on their support.
For a PhyloILM every combination is scored, including the sequence term
at the requested power. The function throws if exact enumeration would
exceed `max_assignments`. A corrected candidate pool in a sampler does
not give the exact sum. Use [`replay`](@ref) for separate log components
at specified assignments.
"""
function logtarget(fit::MCMC, s::EpidemicState; integrate_sources=nothing,
                   max_assignments::Int=64, target::GeneticTarget=fit.problem.target)
  integrate_sources === nothing && return logtarget(target,replay(fit,s))
  prob, h = fit.problem, s.history
  _fit_support(fit,h) === nothing || return -Inf
  m, p = _draw_model(fit,h), _fit_parameters(prob,s)
  _check_history(m,h)
  score = _score!(LikelihoodWorkspace(m),m,h,p,prob.law,prob.data,prob.priors)
  base = _marginal(score)
  isfinite(base) || return -Inf
  return base + _parent_sum(m,h,p,_state_links(s,h),integrate_sources,max_assignments,target)
end
logtarget(fit::MCMC, d::HistoryDraw; kwargs...) = logtarget(fit,d.state;kwargs...)

"""
    replay(fit, chain, row=length(chain.draws))

Independently recompute the five contributions to a saved draw. The
default row is the last saved row, which may precede `chain.current`
when thinning. For the current state use `replay(fit, chain.current)`.
One-pass fits retain first-jump conditioning and hard date bounds.
"""
function replay(fit::MCMC{S,M}, chain::MarkovChain{S,M},
                row::Integer=length(chain.draws); kwargs...) where {S,M}
  return replay(fit, chain.draws[row]; kwargs...)
end
