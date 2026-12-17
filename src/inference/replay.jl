# The compact courses keep their historical conditioning on the first
# finite event and fixed set of observed cases. A hard delay bound contributes
# zero within its support. It is not a fitted report-delay density.
function _course_observation_score(m::MCMC{S}, events) where S
  obs, ee = m.event_observations, m.event_extents
  for i in eachindex(obs.infection)
    pending = false
    for edge in _course(S)
      pending = pending || edge.from == m.starting_states[i]
      state = edge.to
      t = events[state][i]
      report = state == State_E ? obs.infection[i] : obs[state][i]
      if !pending
        t == -Inf || return -Inf
        (state == State_E || report == -Inf || isnan(report)) || return -Inf
      elseif isnan(report)
        isnan(t) || return -Inf
      else
        state == State_R && isnan(events.infection[i]) && return -Inf
        isfinite(t) && isfinite(report) || return -Inf
        lo, hi = _bounds(i, state, ee, obs, events)
        lo <= t <= hi || return -Inf
      end
    end
  end
  return 0.0
end

# Replay always traverses the graph independently of the optimized sampler.
# In particular, a cached risk or a stale ancestor cannot verify itself.
function _course_model(fit::MCMC{S,M}, h, parameters) where {S<:DiseaseStateSequence,M}
  genetics = M === PhyloILM ? GeneticData(parameters.substitution,
      _legacy_samples(fit.event_observations); root=:legacy) : nothing
  return EpidemicModel(M, S, fit.population, fit.starting_states, h.window,
                       fit.risk_functions; conditioning=:legacy, genetics=genetics,
                       tnprior=fit.transmission_network_prior)
end

function replay(fit::MCMC{S,M}, draw::HistoryDraw; workspace=nothing, incremental::Bool=false) where {S<:DiseaseStateSequence,M}
  h, p = draw.history, draw.parameters
  events = getfield(draw, :history) isa Events ? getfield(draw, :history) : Events{S}(h)
  observation = _course_observation_score(fit, events)
  prior = logprior(p.risk, fit.risk_priors)
  M === PhyloILM && (prior += logprior(p.substitution, fit.substitution_model_prior))
  h.initial == fit.starting_states || return HistoryScore(-Inf, 0, observation, prior, 0)
  model = _course_model(fit, h, p)
  score = replay(model, h, p; sources=draw.sources, workspace=workspace, incremental=incremental)
  return HistoryScore(score.epidemic, score.source, observation, prior, score.genetic)
end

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

"""
    sample_sources([rng,] fit, chain, row=length(chain.draws))

Generate a coherent transmission network conditional on a saved
conventional one-pass history and the matching risk parameters.
"""
function sample_sources(rng::AbstractRNG, m::MCMC{S,ILM},
                        mc::MarkovChain{S,ILM}, row::Integer=length(mc.draws)) where S<:DiseaseStateSequence
  d = mc.draws[row]
  h, p = d.history, d.parameters
  links = sample_sources(rng, _course_model(m, h, p), h, p)
  return TransmissionNetwork(h, links)
end

sample_sources(m::MCMC{S,ILM}, mc::MarkovChain{S,ILM},
               row::Integer=length(mc.draws)) where S<:DiseaseStateSequence =
  sample_sources(_default_rng(), m, mc, row)

"""
    source_probabilities(fit::MCMC; burnin=0, thin=1)

Return a `TNDistribution` of mean conditional source probabilities for
a conventional one-pass fit. All draws have the same case set. Only the
requested person-level probability matrix needs quadratic storage.
"""
function source_probabilities(m::MCMC{S,ILM}; burnin::Integer=0, thin::Integer=1) where S<:DiseaseStateSequence
  n = individuals(m.population)
  external, internal = zeros(n), zeros(n, n)
  count = 0
  for (_, _, d) in _retained(m, burnin, thin)
    count += 1
    h, p = d.history, d.parameters
    supported = _each_source(_course_model(m, h, p), h, p) do child, options
      for (source, logprob) in options
        if source === nothing
          external[child.individual] += exp(logprob)
        else
          internal[source.individual, child.individual] += exp(logprob)
        end
      end
      return true
    end
    supported || throw(ArgumentError("A saved acquisition has no supported source"))
  end
  external ./= count
  internal ./= count
  external[m.starting_states .!= State_S] .= 1.0
  return TNDistribution(external, internal)
end
