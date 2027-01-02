# All three algorithms start from scored states. Particle rejuvenation
# and replica initialization need fresh tuning without a recorded row.
function _scored_chain(fit::MCMC{M}, d, rng; save_initial=true) where M
  return _chain(M, d, rng, _ParameterBlocks();
                save_initial=save_initial,analysis_id=fit.problem.analysis_id)
end

function _stored_start(fit::MCMC, s)
  p = _fit_parameters(fit.problem,s)
  links = s.transmissions
  z = links === nothing ? nothing : collect(Transmission,links)
  return EpidemicState(copy(s.history), z, deepcopy(p))
end

function _checked_chain(fit, state, rng; save_initial=true)
  s = _stored_start(fit,state)
  score = replay(fit,s; incremental=_checked_incremental(fit.model,s.history))
  isfinite(sum(score)) || throw(ArgumentError("The initial state has zero posterior support"))
  _check_starting_dates(fit.problem,s.history)
  return _scored_chain(fit, HistoryDraw(s,score), rng; save_initial=save_initial)
end

"""
    MarkovChain([rng,] fit, state::EpidemicState)
    start!([rng,] fit, state::EpidemicState)

Replay a complete initial state under the receiving fit. Supply one
transmission per acquisition in TNILM and PhyloILM, and none in ILM.
Fixed parameter values and observations come from the fit.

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
