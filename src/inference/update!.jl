# A valid decision can leave all parameters, dates or parents unchanged.
# Keep infeasible attempts distinct from ordinary Metropolis rejection.
function _tally!(chain, label, kind, accepted, changed, started; feasible=true)
  counters = get!(() -> _MoveStats(kind), chain.stats, label)
  outcome = !feasible ? :infeasible : accepted ? :accepted : :rejected
  _count_move!(counters, outcome, changed, started)
end

_changed_risks(a, b) = a !== b && !isequal(_risk_groups(a), _risk_groups(b))
_changed_dates(a, b) = a !== b && (!isequal(a.infection, b.infection) ||
  !isequal(a.exposure, b.exposure) || !isequal(a.removal, b.removal))
_changed_links(a, b) = a !== b && (a.external != b.external || a.internal != b.internal)

# Partition without dropping the remainder when the event count is not divisible.
_event_batch(n::Integer, batches::Integer, batch::Integer) =
  (fld(n * (batch-1), batches)+1):fld(n * batch, batches)

# Reuse the reference replay, without overwriting proposed source weights
# or the pair cache. Both calls use the same legacy endpoints and order.
function _course_reference(work, m, rp, events)
  process = _course_process(work.course.event_rates, m.risk_functions, m.population,
                            m.starting_states, nothing)
  path = _ordered_events(work, events)
  ll = _path_logdensity!(work, process, path, (risk=rp,);
                         window=process.window, accumulator=_ExactRate)
  return ll
end

function _course_difference(work, m, old, rp, events, proposed, q, h)
  _wide_replay(old) || return proposed - old
  return Float64(_course_reference(work, m, q, h) - _course_reference(work, m, rp, events))
end

# A callback owns one transition targeting the risk conditional. Its
# probes can visit many parameter vectors, so none may use the retained
# rate cache. Score the returned vector afresh, even if it was probed.
function _update_risk(rng, update, m, rp, events, network, work, epidemic)
  offset = _wide_replay(epidemic) ? _course_reference(work, m, rp, events) : nothing
  function evaluate(x, cache)
    x isa AbstractVector{<:Real} || throw(ArgumentError("Expected a risk parameter vector"))
    candidate = _like(rp, Vector{Float64}(x))
    prior = logprior(candidate, m.risk_priors)
    isfinite(prior) || return nothing
    ll, rates, ids = _case_likelihood(m, candidate, events, work, cache)
    base = prior + ll
    isfinite(base) && _has_network_support(rates, m.transmission_network_prior, ids) || return nothing
    terms = _case_terms(m, network, rates, ids)
    score = terms === nothing ? base : base + sum(terms)
    isfinite(score) || return nothing
    return (risk=candidate, epidemic=ll, terms=terms, score=score, prior=prior)
  end
  function logdensity(x)
    probe = evaluate(x, nothing)
    probe === nothing && return -Inf
    offset === nothing && return probe.score
    relative = _course_reference(work, m, probe.risk, events) - offset
    return Float64(relative) + probe.prior + (probe.terms === nothing ? 0.0 : sum(probe.terms))
  end
  x = update(rng, logdensity, convert(Vector{Float64}, rp))
  cache = _proposal_cache!(work, individuals(events))
  accepted = evaluate(x, cache)
  accepted === nothing &&
    throw(ArgumentError("risk_update returned parameters outside the conditional support"))
  return accepted.risk, accepted.epidemic, accepted.terms, cache
end

# A clock-only proposal leaves the epidemic and the source weights
# unchanged. Screen with the upper bound log P(alignment | tree) <= 0.
function _update_substitution(rng, fit, d, covariance, cache, target)
  p, score = d.parameters, d.score
  sm = generate(rng, fit.substitution_model, p.substitution, covariance)
  parameters = (risk=p.risk, substitution=sm)
  prior = _parameter_prior(parameters, fit.problem.priors)
  logu = log(rand(rng))
  isfinite(prior) || return d, false, false
  change = prior - score.prior
  logu <= change - _sequence_term(target, score.genetic) || return d, false, true
  h, z = _stored_history(d), _stored_links(d)
  sequence = _genetic_score(fit.problem.model, h, parameters, z, cache)
  ratio = change + _sequence_term(target, sequence - score.genetic)
  proposed = HistoryScore(score.epidemic, score.source, score.observation, prior, sequence)
  feasible = isfinite(sum(proposed))
  accepted = feasible && logu <= ratio
  _finish_genetic_proposal!(cache, accepted)
  return accepted ? HistoryDraw(h, parameters, z, proposed) : d, accepted, feasible
end

# One proposal for a fixed case set. A batch may change several dates
# and their parents together. Test the reverse date law with the proposed
# parents. Only the redrawn parents cancel against a source proposal.
function _batch_proposal(rng, fit::MCMC{T,M}, work, d, terms, cache, target,
                         Σrp, Σsm, σ, kind, indices, split, couple, children) where {T,M}
  old = d.score
  p = d.parameters
  history, parents = _stored_history(d), _stored_links(d)
  events, network = history, parents
  q = p
  if kind === :parameters
    rp = generate(rng, RiskParameters{T}, p.risk, Σrp)
    sm = M === PhyloILM && !split ? generate(rng, fit.substitution_model, p.substitution, Σsm) :
                                  p.substitution
    q = (risk=rp, substitution=sm)
    cache = _proposal_cache!(work, individuals(events))
  elseif kind === :dates
    events, forward = _propose_events(rng, history, indices, σ, fit.event_extents,
                                      fit.event_observations, parents, children)
  end

  logu = log(rand(rng))
  if kind === :dates
    isfinite(forward) && isfinite(_course_observation_score(fit,events)) || return nothing, false
  end
  prior = _parameter_prior(q, fit.problem.priors)
  isfinite(prior) || return nothing, false
  epidemic, rates, ids = _case_likelihood(fit, q.risk, events, work, cache)
  isfinite(epidemic) && _has_network_support(rates, fit.transmission_network_prior, ids) ||
    return nothing, false

  redrawn = if kind === :dates && couple
    [id for id in indices if id <= individuals(events)]
  elseif kind === :source && !isempty(ids)
    [sample(rng, ids)]
  else
    Int[]
  end
  if !isempty(redrawn)
    network = generate(rng, TransmissionNetwork, parents, rates, fit, redrawn)
  end
  change = _course_difference(work, fit, old.epidemic, p.risk, history,
                              epidemic, q.risk, events) + (prior - old.prior)
  if kind === :dates
    reverse = _event_logproposal(history, events, indices, σ, fit.event_extents,
                                 fit.event_observations, network, children)
    change += reverse - forward
  end
  next_terms = _case_terms(fit,network,rates,ids)
  source = next_terms === nothing ? 0. : sum(next_terms)
  if next_terms !== nothing
    change += _retained_network_logratio(next_terms,terms,redrawn)
  end
  isfinite(change) && isfinite(source) || return nothing, false

  sequence = old.genetic
  if M === PhyloILM && !(split && kind === :parameters)
    logu <= change - _sequence_term(target, sequence) || return nothing, true
    sequence = _genetic_score(fit.problem.model, events, q, network, work.genetics)
    change += _sequence_term(target, sequence - old.genetic)
  end
  score = HistoryScore(epidemic, source, 0., prior, sequence)
  isfinite(sum(score)) || return nothing, false
  logu <= change || return nothing, true
  return (HistoryDraw(events,q,network,score), next_terms, cache), true
end

function _batch_label(kind, phylo, split, couple)
  if kind === :parameters
    return phylo && !split ? "Risk and substitution" : "Risk"
  elseif kind === :dates
    return couple ? "Dates and sources" : "Dates"
  end
  return "Sources"
end

function _course_sweep(rng, mc, fit::MCMC{S,M}, Σrp, Σsm, σ, target, condition, split, couple;
                       risk_update=nothing, event_batches::Union{Int,Nothing}=nothing,
                       transmission_rate_cache=nothing, likelihood_workspace=nothing) where {S,M}
  phylo = M === PhyloILM
  n = individuals(fit.population)
  work = likelihood_workspace === nothing ? LikelihoodWorkspace(S,n,M) : likelihood_workspace
  (M === ILM) == (work.course.transmission_rates === nothing) ||
    throw(ArgumentError("Wrong workspace for $M"))
  phylo && work.genetics === nothing && (work.genetics = _GeneticCache())
  cache = transmission_rate_cache
  d = mc.current
  events, original = _stored_history(d), _stored_links(d)
  if σ isa SIRTimeGibbs
    plan = _sir_plan(rng,fit,events,condition,event_batches)
    batches = 0
  else
    order = _date_order(rng,events,fit.event_extents)
    batches = min(something(event_batches,1),length(order))
    batches >= 0 || throw(ArgumentError("Use a nonnegative number of event batches"))
  end

  # A collapsed TNILM sweep has no readable assignments between the
  # first marginalized step and the final Gibbs draw, even on rejection.
  terms = condition ? mc.network_logprobabilities : nothing
  if !condition && M === TNILM
    d = HistoryDraw(events, d.parameters, nothing, _with_source(d.score,0.))
  end
  if split
    start = time_ns()
    previous = d.parameters.substitution
    d, accepted, feasible = _update_substitution(rng, fit, d, Σsm, work.genetics, target)
    changed = !isequal(previous,d.parameters.substitution)
    _tally!(mc,"Substitution",:mh,accepted,changed,start; feasible=feasible)
  end
  if risk_update !== nothing
    start = time_ns()
    previous = d.parameters.risk
    rp, ll, terms, cache = _update_risk(rng, risk_update, fit, previous, events,
                                        _stored_links(d), work, d.score.epidemic)
    p = (risk=rp, substitution=d.parameters.substitution)
    source = terms === nothing ? 0.0 : sum(terms)
    score = HistoryScore(ll,source,0.,_parameter_prior(p,fit.problem.priors),d.score.genetic)
    d = HistoryDraw(events,p,_stored_links(d),score)
    _tally!(mc,"risk_update",:callback,true,_changed_risks(previous,rp),start)
  end

  children = condition && !couple && batches > 0 ? _children(original) : nothing
  rates_match = risk_update !== nothing
  # A separate parent step in a genetic fit uses the sequence-corrected
  # MH ratio. DA_couple redraws just the parents in each date batch.
  last_step = phylo && !couple ? batches+1 : batches
  for i in (risk_update === nothing ? 0 : 1):last_step
    start = time_ns()
    kind = i == 0 ? :parameters : i <= batches ? :dates : :source
    indices = kind === :dates ? order[_event_batch(length(order),batches,i)] : nothing
    proposal, feasible = _batch_proposal(rng, fit, work, d, terms, cache, target,
                                         Σrp, Σsm, σ, kind, indices, split, couple, children)
    accepted = rates_match = proposal !== nothing
    _finish_genetic_proposal!(work.genetics, accepted)
    changed = false
    if accepted
      old = d
      d, terms, cache = proposal
      changed = _changed_risks(old.parameters.risk,d.parameters.risk) ||
                _changed_dates(_stored_history(old),_stored_history(d)) ||
                _changed_links(_stored_links(old),_stored_links(d)) ||
                !isequal(old.parameters.substitution,d.parameters.substitution)
    end
    label = _batch_label(kind,phylo,split,couple)
    _tally!(mc,label,:mh,accepted,changed,start; feasible=feasible)
  end

  if M === TNILM
    h, rp, score = _stored_history(d), d.parameters.risk, d.score
    if σ isa SIRTimeGibbs
      h = _sir_times(rng, σ, fit, rp, h, original, cache, plan, mc)
      ll, rates, ids = _case_likelihood(fit, rp, h, work, cache)
      isfinite(ll) && isfinite(_course_observation_score(fit,h)) ||
        error("SIR time update left the epidemic or report support")
      score = HistoryScore(ll,0.,0.,score.prior,0.)
    elseif rates_match
      rates, ids = work.course.transmission_rates, work.course.transmissions
    else
      _, rates, ids = _case_likelihood(fit, rp, h, work, cache; score=false)
    end
    start = time_ns()
    net = generate(rng, TransmissionNetwork, rates, fit, ids)
    terms = _case_terms(fit,net,rates,ids)
    isfinite(sum(terms)) || error("Sampled network has zero conditional probability")
    d = HistoryDraw(h,d.parameters,net,_with_source(score,sum(terms)))
    _tally!(mc,"Sources",:gibbs,true,_changed_links(original,net),start)
  end
  M === ILM || _retain_cache!(transmission_rate_cache, cache)
  return d, terms
end

function _course_transition(rng::AbstractRNG, mc::MarkovChain{S,M}, fit::MCMC{S,M},
                            Σrp::Matrix{Float64}, σ::Union{Float64,SIRTimeGibbs};
                            condition_on_network::Bool=σ isa SIRTimeGibbs,
                            kwargs...) where {S<:DiseaseStateSequence,M<:_NonSequenceILM}
  M === ILM && (condition_on_network || σ isa SIRTimeGibbs) &&
    throw(ArgumentError("Network-conditioned moves require a TNILM"))
  σ isa SIRTimeGibbs && S !== SIR && throw(ArgumentError("SIRTimeGibbs requires SIR"))
  return _course_sweep(rng,mc,fit,Σrp,nothing,σ,GeneticTarget(),condition_on_network,
                       false,false;kwargs...)
end

function _course_transition(rng::AbstractRNG, mc::MarkovChain{S,PhyloILM}, fit::MCMC{S,PhyloILM},
                            Σrp::Matrix{Float64}, Σsm::Matrix{Float64}, σ::Float64,
                            target::GeneticTarget=GeneticTarget(); DA_couple::Bool=false,
                            split_parameters::Bool=false, risk_update=nothing,
                            kwargs...) where S<:DiseaseStateSequence
  risk_update === nothing || split_parameters ||
    throw(ArgumentError("A PhyloILM risk_update requires split_parameters=true"))
  return _course_sweep(rng,mc,fit,Σrp,Σsm,σ,target,true,split_parameters,DA_couple;
                       risk_update=risk_update,kwargs...)
end

function update!(rng::AbstractRNG, mc::MarkovChain{S,M}, fit::MCMC{S,M},
                 Σrp::Matrix{Float64}, σ::Union{Float64,SIRTimeGibbs}; save_every::Integer=1,
                 risk_update=nothing, kwargs...) where {S<:DiseaseStateSequence,M<:_NonSequenceILM}
  save_every >= 0 || throw(ArgumentError("save_every must be nonnegative"))
  risk_update === nothing && _check_risk_covariance(fit,Σrp)
  step = _course_transition(rng,mc,fit,Σrp,σ;risk_update=risk_update,kwargs...)
  return _advance!(mc,step,save_every)
end

function update!(rng::AbstractRNG, mc::MarkovChain{S,PhyloILM}, fit::MCMC{S,PhyloILM},
                 Σrp::Matrix{Float64}, Σsm::Matrix{Float64}, σ::Float64,
                 target::GeneticTarget=GeneticTarget(); save_every::Integer=1,
                 risk_update=nothing, kwargs...) where S<:DiseaseStateSequence
  save_every >= 0 || throw(ArgumentError("save_every must be nonnegative"))
  risk_update === nothing && _check_risk_covariance(fit,Σrp)
  # A single low-level transition can leave the substitution block frozen.
  size(Σsm) == (0,0) || _check_substitution_covariance(fit,Σsm)
  step = _course_transition(rng,mc,fit,Σrp,Σsm,σ,target;risk_update=risk_update,kwargs...)
  return _advance!(mc,step,save_every)
end

update!(mc::MarkovChain, args...; kwargs...) = update!(_default_rng(), mc, args...; kwargs...)
