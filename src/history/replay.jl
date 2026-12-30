function _jump_rate(work, i, k)
  for a in eachindex(work.person)
    if work.person[a] == i && work.edge[a] == k
      return work.rates[a]
    end
  end
  return 0.0
end

_next_change(m, period) = period <= length(m.changes) ? m.changes[period] : Inf

# Log densities can agree in Float64 while their difference is of
# order one. On this rare path, integrate the supplied floating-point
# rates and dates as exact binary fractions. Widening after adding
# a small pair rate to a large external rate would already be too late.
_wide_replay(x) = abs(x) >= 2.0^40 && isfinite(x)
const _ExactRate = Rational{BigInt}
_add_rate(total::_ExactRate, value) = total + _ExactRate(value)

# Widen before combining terms in a formula as well. Otherwise a
# parameter change in a small term can vanish beside a large baseline.
function _add_term(total::_ExactRate, sign, t, p, feature)
  value = _ExactRate(t.scale) * _ExactRate(feature)
  for key in t.powers
    value *= _ExactRate(_checked_rate(getproperty(p,key)))
  end
  return total + _ExactRate(sign) * value
end
_add_term(total::_RateSum, sign, t, p, feature) =
  _add_rate(total, sign * _term_value(t,p,feature))

function _add_individual_exit(total, r::RateFormula, p, pop, i, states, period, sign)
  @inline function combine(s,t)
    value = _individual_rate(t.coefficient, p, pop, i, states, period)
    return _add_term(s, sign, t, p, value)
  end
  return _formula_sum(combine,r.terms,total)
end

function _add_pair_exit(total, w::RateFormula, p, pop, i, j, states, period, sign)
  @inline function combine(s,t)
    c = t.coefficient
    value = c isa Real ? c : _pair_rate(c, p, pop, i, j, states, period)
    return _add_term(s, sign, t, p, value)
  end
  return _formula_sum(combine,w.terms,total)
end

# A factor made of several terms can lose an additive change. Otherwise
# use the same rounded pair product as the source probability calculation,
# including when the pooled hazard overflows and we sum pairs individually.
_has_sum(r) = r isa RateFormula && length(r.terms) > 1
_has_sum(w::FactorizedRates) = _has_sum(w.recipient) || _has_sum(w.source)

function _add_pair_exit(total::_ExactRate, w::FactorizedRates, p, pop, i, j, states, period, sign)
  _has_sum(w) || return _add_rate(total, sign * _pair_rate(w, p, pop, i, j, states, period))
  a = _add_individual_exit(zero(total), w.recipient, p, pop, i, states, period, sign)
  b = _add_individual_exit(zero(total), w.source, p, pop, j, states, period, 1.0)
  return total + a*b
end

function _add_pair_exit(total::_RateSum, w::FactorizedRates, p, pop, i, j, states, period, sign)
  rate = sign * _pair_rate(w, p, pop, i, j, states, period)
  result = _add_rate(total,rate)
  _wide_replay(rate) && _has_sum(w) || return result
  exact = _add_pair_exit(zero(_ExactRate), w, p, pop, i, j, states, period, sign)
  return _add_rate(result,Float64(exact - _ExactRate(rate)))
end

function _reference_rates!(work, m, p, period, person, ::Type{F}) where F
  total = _rates!(work, m, p, period, person)
  return F === Float64 ? total : _listed_exit_sum(work, m, p, period, F)
end

# Sum the exits in the workspace. A path proposal can keep only the
# free jumps, while full replay includes all exits.
function _listed_exit_sum(work, m, p, period, ::Type{F}) where F
  exact = zero(F)
  for k in eachindex(work.rates)
    r = values(m.rates)[work.edge[k]]
    exact = _add_exit(exact, m, p, work.states, period, r, work.person[k], 1.0)
  end
  return exact
end

function _epidemic_difference(work, m, current, p, old, proposed, q, new)
  _wide_replay(old) || return new - old
  a = _path_logdensity!(work, m, current, p; accumulator=_ExactRate)
  b = _path_logdensity!(work, m, proposed, q; accumulator=_ExactRate)
  return Float64(b - a)
end

# Setting person > 0 scores just that subject's proposal law. Others'
# jumps then act as deterministic changes to the proposal's environment.
function _path_logdensity!(work, m, h, p, person=0;
                           conditioning=person == 0 ? m.conditioning : :fixed,
                           window=h.window, accumulator::Type{F}=Float64) where F
  _reset!(work, m)
  time, stop = F.(window)
  period = 1
  ll = zero(F)
  first_jump = conditioning === :first_event
  for e in h
    date = F(e.time)
    time < date <= stop || (conditioning === :first_event && h.ties === :course &&
      time == e.time && time > m.window[1]) || return -Inf
    while _next_change(m, period) <= e.time
      boundary = F(m.changes[period])
      first_jump || (ll -= _reference_rates!(work, m, p, period, person, F) * (boundary - time))
      time = boundary
      period += 1
    end
    total = _reference_rates!(work, m, p, period, person, F)
    first_jump || (ll -= total * (date - time))
    k = m.graph.index[e.transition]
    edge = m.graph.transitions[k]
    i = e.individual
    work.states[i] == edge.from || return -Inf
    if person == 0 || person == i
      rate = F(_jump_rate(work, i, k))
      rate > 0 || return -Inf
      ll += F(first_jump ? _first_jump(rate, total) : log(rate))
      first_jump = false
    end
    work.states[i] = edge.to
    time = date
  end
  conditioning === :first_event && return ll
  # Account for all survivors, including a history with no events.
  while time < stop
    # Promote the date only after comparing it with the Inf sentinel.
    boundary = F(min(window[2], _next_change(m, period)))
    ll -= _reference_rates!(work, m, p, period, person, F) * (boundary - time)
    time = boundary
    period += 1
  end
  return ll
end

function _parameter_prior(p, priors)
  lp = 0.0
  for key in keys(priors)
    term = _prior_logpdf(getproperty(priors, key), getproperty(p, key))
    isfinite(term) || term == -Inf || throw(DomainError(term, "Undefined log prior for $key"))
    lp += term
  end
  return lp
end

_parameter_prior(m, p, priors) = _formula_support(m,p) ? _parameter_prior(p,priors) : -Inf

function _score!(work, m, h, p, law, data, priors;
                 incremental=false, refresh=false, previous=nothing)
  prior = _parameter_prior(m, p, priors)
  if !isfinite(prior)
    prior == -Inf || throw(DomainError(prior, "A prior returned an undefined log density"))
    return HistoryScore(0, 0, 0, -Inf, 0)
  end
  same_path = previous !== nothing && h === previous.history
  epidemic = same_path ? _prepared_epidemic(work,m,previous,p) : nothing
  if epidemic === nothing
    table = incremental ? _configure!(work.updates, m; refresh=refresh) : nothing
    epidemic = table === nothing ? _path_logdensity!(work, m, h, p) :
                                  _sweep_logdensity!(work, m, h, p, table)
  end
  observed = if law === nothing
    0.0
  elseif same_path && _fixed_evidence(law)
    previous.score.observation
  else
    observation_loglikelihood(h, law, data, p)
  end
  return HistoryScore(epidemic, 0, observed, prior, 0)
end

"""
    replay(model, state::EpidemicState; kwargs...)
    replay(model, history, parameters=NamedTuple();
           sources=nothing, data=nothing, law=..., priors=NamedTuple(),
           samples=nothing,
           workspace=nothing, incremental=false)

Replay the process alone when both `law` and `data` are omitted. Supply
`data` to score it under `model.observations`. An explicit `law` overrides
that choice and can receive `nothing` for a custom observation. An empty
report collection represents observed silence. Replaying a fit includes
its recorded evidence automatically.

Recompute all terms from the original model, including endpoint survival
for fixed follow-up. With `conditioning=:first_event`, condition the first jump on
a jump occurring and stop at the last jump. TNILM and PhyloILM need one source
per acquisition. An impossible assignment has log probability `-Inf`.
For an `ILM`, sources are integrated out. The optional
`priors` named tuple maps parameter names to independent distributions.
By default recompute every hazard at every jump. With `incremental=true`,
update only affected exits for arrays, constants and [`LocalRate`](@ref)
callbacks. Bare callbacks always use the general calculation.
"""
function replay(m::EpidemicModel{M}, h::History, p=NamedTuple();
                sources=nothing, data=nothing, law=data === nothing ? nothing : m.observations,
                priors=NamedTuple(),
                samples=nothing, workspace=nothing, incremental::Bool=false) where M
  m = _bind_samples(m,samples)
  _check_history(m, h)
  law === nothing && data !== nothing && throw(ArgumentError("Missing observation law"))
  if M !== ILM
    sources isa AbstractVector{Transmission} || throw(ArgumentError("$M needs episode links"))
  elseif sources !== nothing
    throw(ArgumentError("Sources require TNILM or PhyloILM"))
  end
  work = workspace === nothing ? LikelihoodWorkspace(m) : workspace
  incremental && (m = _with_rate_cache(m))
  score = _score!(work, m, h, p, law, data, priors; incremental=incremental, refresh=true)
  return _joint_score(m, h, p, sources, score)
end

replay(m::EpidemicModel, s::EpidemicState; kwargs...) =
  replay(m, s.history, s.parameters; sources=s.transmissions, kwargs...)

function _joint_score(m::EpidemicModel{M}, h, p, sources, score, genetics=nothing) where M
  M === ILM && return score
  isfinite(score.prior) || return score
  source = _source_score(m, h, p, sources)
  if M === PhyloILM && isfinite(source) && isfinite(_marginal(score))
    genetic = _genetic_score(m, h, p, sources, genetics)
    return HistoryScore(score.epidemic, source, score.observation, score.prior, genetic)
  end
  return _with_source(score, source)
end
