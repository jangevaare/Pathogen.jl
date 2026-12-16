"""
    HistoryScore

Separate log contributions to a saved draw. `sum(score)` gives the target
log density. Proposal corrections are never stored. A marginalized source
or absent genetic term contributes zero.
"""
struct HistoryScore
  epidemic::Float64
  source::Float64
  observation::Float64
  prior::Float64
  genetic::Float64
end

_marginal(s::HistoryScore) = s.epidemic + s.observation + s.prior + s.genetic
Base.sum(s::HistoryScore) = _marginal(s) + s.source
_with_source(s::HistoryScore, v) = HistoryScore(s.epidemic, v, s.observation, s.prior, s.genetic)

function _jump_rate(work, i, k)
  for a in eachindex(work.person)
    if work.person[a] == i && work.edge[a] == k
      return work.rates[a]
    end
  end
  return 0.0
end

_next_change(m, period) = period <= length(m.changes) ? m.changes[period] : Inf

# Setting person > 0 scores just that subject's proposal law. Others'
# jumps then act as deterministic changes to the proposal's environment.
function _path_logdensity!(work, m, h, p, person=0)
  _reset!(work, m)
  time, stop = m.window
  period = 1
  ll = 0.0
  for e in h
    time < e.time <= stop || return -Inf
    while _next_change(m, period) <= e.time
      boundary = m.changes[period]
      ll -= _rates!(work, m, p, period, person) * (boundary - time)
      time = boundary
      period += 1
    end
    total = _rates!(work, m, p, period, person)
    ll -= total * (e.time - time)
    k = m.graph.index[e.transition]
    edge = m.graph.transitions[k]
    i = e.individual
    work.states[i] == edge.from || return -Inf
    if person == 0 || person == i
      rate = _jump_rate(work, i, k)
      rate > 0 || return -Inf
      ll += log(rate)
    end
    work.states[i] = edge.to
    time = e.time
  end
  # Account for all survivors, including a history with no events.
  while time < stop
    boundary = min(stop, _next_change(m, period))
    ll -= _rates!(work, m, p, period, person) * (boundary - time)
    time = boundary
    period += 1
  end
  return ll
end

function _parameter_prior(p, priors)
  lp = 0.0
  for key in keys(priors)
    lp += logpdf(getproperty(priors, key), getproperty(p, key))
  end
  return lp
end

function _score!(work, m, h, p, law, data, priors)
  prior = _parameter_prior(p, priors)
  isfinite(prior) || return HistoryScore(0, 0, 0, -Inf, 0)
  epidemic = _path_logdensity!(work, m, h, p)
  observed = law === nothing ? 0.0 : observation_loglikelihood(h, law, data, p)
  return HistoryScore(epidemic, 0, observed, prior, 0)
end

"""
    replay(model, history, parameters=NamedTuple();
           sources=nothing, law=nothing, data=nothing, priors=NamedTuple(),
           workspace=nothing)

Recompute all terms of a path density over the model's fixed interval,
including both endpoint waiting times. A `TNILM` needs exactly one source
per acquisition. An impossible assignment has log probability `-Inf`.
For a `ContinuousTimeILM`, sources are integrated out. The optional
`priors` named tuple maps parameter names to independent distributions.
"""
function replay(m::EpidemicModel{M}, h::History, p=NamedTuple();
                sources=nothing, law=nothing, data=nothing, priors=NamedTuple(),
                workspace=nothing) where M
  _check_history(m, h)
  law === nothing && data !== nothing && throw(ArgumentError("Missing observation law"))
  if M == TNILM
    sources isa AbstractVector{EpisodeLink} || throw(ArgumentError("TNILM needs episode links"))
  elseif sources !== nothing
    throw(ArgumentError("Sources require a TNILM"))
  end
  work = workspace === nothing ? HistoryWorkspace(m) : workspace
  score = _score!(work, m, h, p, law, data, priors)
  if M == TNILM && isfinite(score.prior)
    return _with_source(score, _source_score(m, h, p, sources))
  end
  return score
end
