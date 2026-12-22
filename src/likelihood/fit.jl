# Fit-level replay checks the same component scores for both storage
# formats. A case series has no fixed observation horizon, so use its
# first and last events. A fixed window must match the supplied model.
_draw_model(fit::MCMC, h) = fit.model
_draw_model(fit::MCMC{<:DiseaseStateSequence}, h) = _model_with(fit.model; window=h.window)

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

_fit_parameters(::_ReportedCases, d::Union{HistoryDraw,EpidemicState}) = d.parameters

"""
    replay(fit::MCMC, state::EpidemicState; workspace=nothing)
    replay(fit::MCMC, draw::HistoryDraw; workspace=nothing)

Independently replay a saved history with the fit's model, data, priors
and fixed parameters. Only parameters with priors come from the draw.
Use model-level replay to specify other fixed inputs.
"""
replay(fit::MCMC, d::HistoryDraw; kwargs...) = replay(fit, d.state; kwargs...)

function replay(fit::MCMC, s::EpidemicState; workspace=nothing, incremental::Bool=false)
  prob, h = fit.problem, s.history
  if prob isa _ReportedCases
    h.initial == fit.model.initial || return HistoryScore(-Inf, 0, 0, 0, 0)
  elseif !_allowed_path(prob, h) || !_same_fixed_paths(fit, h)
    return HistoryScore(0, 0, 0, -Inf, 0)
  end
  return replay(_draw_model(fit, h), h, _fit_parameters(prob, s);
                data=prob.data, priors=prob.priors, sources=s.transmissions,
                workspace=workspace, incremental=incremental)
end

logtarget(fit::MCMC, state::EpidemicState) = logtarget(fit.problem, replay(fit, state))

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
