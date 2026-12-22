# All three algorithms start from scored states. Particle rejuvenation
# and replica initialization need fresh tuning without a recorded row.
function _scored_chain(fit::MCMC{DiseaseGraph,M}, d, rng; save_initial=true) where M
  return _chain(DiseaseGraph, M, d, rng, _ParameterBlocks();
                save_initial=save_initial,analysis_id=fit.problem.analysis_id)
end

function _source_terms(fit, d)
  links = d.sources
  links === nothing && return nothing
  h = d.history
  terms = zeros(length(h.initial))
  logp = _source_score(_draw_model(fit,h), h, d.parameters, links, terms)
  isfinite(logp) || throw(ArgumentError("Initial parents have zero probability"))
  return terms
end

function _scored_chain(fit::MCMC{S,M}, d, rng; save_initial=true,
                       terms=_source_terms(fit,d)) where {S<:DiseaseStateSequence,M<:AbstractILM}
  return _chain(S, M, d, rng, _course_tuning(terms,d.parameters.substitution);
                save_initial=save_initial,analysis_id=fit.problem.analysis_id)
end

function _stored_start(fit::MCMC{DiseaseGraph}, s)
  p = _fit_parameters(fit.problem,s)
  links = s.transmissions
  z = links === nothing ? nothing : collect(Transmission,links)
  return EpidemicState(copy(s.history), z, deepcopy(p))
end

function _stored_start(fit::MCMC{S,M}, s) where {S<:DiseaseStateSequence,M<:AbstractILM}
  p = _fit_parameters(fit.problem,s)
  h, links = s.history, s.transmissions
  _check_history(_draw_model(fit,h),h)
  net = links === nothing ? nothing : TransmissionNetwork(h,links)
  return EpidemicState(Events{S}(h), net, deepcopy(p))
end

function _checked_chain(fit, state, rng; save_initial=true)
  s = _stored_start(fit,state)
  score = replay(fit,s; incremental=_checked_incremental(fit.model,s.history))
  isfinite(sum(score)) || throw(ArgumentError("The initial state has zero posterior support"))
  return _scored_chain(fit, HistoryDraw(s,score), rng; save_initial=save_initial)
end

"""
    MarkovChain([rng,] fit, state::EpidemicState)
    start!([rng,] fit, state::EpidemicState)

Replay a complete initial state under the receiving fit. Supply one
transmission per acquisition in TNILM and PhyloILM, and none in ILM.
Fixed parameter values and observations come from the fit. A one-pass
state uses `(risk=rp,)` or `(risk=rp, substitution=sm)`. Its event IDs
are canonicalized to the corresponding date columns on import.

`MarkovChain` returns a fresh independent chain. `start!` also appends it
to the fit. Adaptation starts at sweep zero. To continue an existing
chain with its random stream and tuning, use [`iterate!`](@ref) instead.
"""
MarkovChain(rng::AbstractRNG, fit::MCMC, state::EpidemicState) =
  _checked_chain(fit,state,MersenneTwister(rand(rng,UInt64)))
MarkovChain(fit::MCMC, state::EpidemicState) = MarkovChain(_default_rng(),fit,state)

function start!(rng::AbstractRNG, fit::MCMC, state::EpidemicState)
  push!(fit.markov_chains, MarkovChain(rng,fit,state))
  return fit
end
