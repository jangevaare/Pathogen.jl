_draw_model(fit::MCMC, history) = fit.problem.model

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


function _fit_support(problem, history)
  history isa History || throw(ArgumentError("Supply a completed history"))
  _check_history(problem.model, history)
  if !_allowed_path(problem, history)
    return HistoryScore(0, 0, -Inf, 0, 0)
  end
  return nothing
end

function replay(problem::InferenceProblem, state::EpidemicState; workspace=nothing, incremental=false,
                priors=problem.priors)
  history = state.history
  unsupported = _fit_support(problem, history)
  unsupported === nothing || return unsupported
  return replay(problem.model, history, _fit_parameters(problem, state);
                law=problem.law, data=problem.data, priors=priors,
                sources=state.transmissions, workspace=workspace, incremental=incremental)
end
replay(fit::MCMC, state::EpidemicState; kwargs...) = replay(fit.problem, state; kwargs...)
replay(fit::MCMC, draw::HistoryDraw; kwargs...) = replay(fit, draw.state; kwargs...)
replay(fit::MCMC, chain::MarkovChain, row::Integer=length(chain.draws); kwargs...) =
  replay(fit, chain.draws[row]; kwargs...)

"""
    logprior(parameters, priors)
    logprior(problem, parameters)

Add the log densities or log probabilities of the named parameters with
priors. Fixed inputs contribute nothing. A value outside its support
gives `-Inf`. Use the same coordinates as the rate and clock functions.
"""
function logprior(parameters::NamedTuple, priors::NamedTuple)
  for name in keys(priors)
    haskey(parameters, name) || throw(ArgumentError("Missing value for $name"))
  end
  return _parameter_prior(parameters, priors)
end
logprior(problem::InferenceProblem, parameters::NamedTuple) = logprior(parameters, problem.priors)

"""
    loglikelihood(problem, state)

Evaluate the complete-data log likelihood. It includes the epidemic,
any assigned sources, the records and the sequences at genetic power one.
The unobserved history and retained links are part of the supplied state.
An observed-data likelihood would integrate over those unknowns. This
calculation omits priors, so a change of prior alone leaves it unchanged.
"""
loglikelihood(problem::InferenceProblem, state::EpidemicState) =
  sum(replay(problem, state; priors=NamedTuple()))
loglikelihood(fit::MCMC, state::EpidemicState) = loglikelihood(fit.problem, state)

# A skipped calculation has no numerical value. In particular, a sequence
# likelihood we could not evaluate should never look like a perfect match.
function _audit_failure(reason; epidemic=missing, source=missing, observation=missing,
                        genetic=missing, prior=missing)
  terms = (; epidemic, source, observation, genetic, prior, failed_check=reason)
  return (value=-Inf, components=terms)
end

function _audit_score(value, score, model)
  isfinite(value) && return (value=value, components=score)
  score.prior == -Inf && return _audit_failure(:prior; prior=-Inf)
  failed = score.epidemic == -Inf ? :epidemic :
           score.observation == -Inf ? :observation :
           score.source == -Inf ? :source : :genetic
  genetic = model isa EpidemicModel{PhyloILM} && failed != :genetic ? missing : score.genetic
  return _audit_failure(failed; score.epidemic, score.source, score.observation,
                        score.prior, genetic)
end

"""
    logtarget(problem, state; components=false, target=problem.target)
    logtarget(fit, state; components=false, target=fit.problem.target)
    logtarget(target, draw.components)

Reconstruct the outbreak in time order and return the log posterior up
to a constant. This is the joint density of parameters, unobserved events
and any retained links, given the study records. With `components=true`,
read `answer.value` and the unweighted terms in `answer.components`.
An impossible history gives `-Inf`. Its audit names the failed check
and marks skipped calculations as `missing`.

An acquisition at total rate 5 with assigned contribution 2 adds
`log(5)` to the epidemic term and `log(2/5)` to the source term.
Only the sequence term is multiplied by the genetic power. The default
is the power bound to this problem, usually one. Supply `target` to
evaluate the same state at another power. Reading
`draw.components` reuses the saved calculation. Pass `draw.state` to
evaluate the evidence again.

Use `integrate_sources=:all` or a collection of child [`EpisodeID`](@ref)s
to sum over possible parents, keeping other assignments fixed. Exact
enumeration for a PhyloILM stops at `max_assignments`. A sum over
different genealogies has no single set of raw components.
"""
function logtarget(problem::InferenceProblem, state::EpidemicState; components::Bool=false,
                   integrate_sources=nothing, max_assignments::Int=64,
                   target::GeneticTarget=problem.target)
  history = state.history
  components && integrate_sources !== nothing &&
    throw(ArgumentError("Request components for a specific assignment of parents"))
  if _fit_support(problem, history) !== nothing
    return components ? _audit_failure(:path_constraints; observation=-Inf) : -Inf
  end
  model, parameters = problem.model, _fit_parameters(problem, state)
  if integrate_sources === nothing
    score = replay(model, history, parameters; law=problem.law, data=problem.data,
                   priors=problem.priors, sources=state.transmissions)
    value = logtarget(target, score)
    return components ? _audit_score(value, score, model) : value
  end
  score = _score!(LikelihoodWorkspace(model), model, history, parameters, problem.law,
                  problem.data, problem.priors)
  base = _marginal(score)
  isfinite(base) || return -Inf
  return base + _parent_sum(model, history, parameters, state.transmissions, integrate_sources,
                            max_assignments, target)
end
logtarget(fit::MCMC, state::EpidemicState; kwargs...) = logtarget(fit.problem, state; kwargs...)
logtarget(input::Union{InferenceProblem,MCMC}, draw::HistoryDraw; kwargs...) =
  logtarget(input, draw.state; kwargs...)
logtarget(fit::MCMC, score::HistoryScore; kwargs...) = logtarget(fit.problem, score; kwargs...)
