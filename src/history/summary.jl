function _retained(fit, burnin, thin)
  isempty(fit.markov_chains) && throw(ArgumentError("Start a chain first"))
  burnin >= 0 && thin > 0 || throw(ArgumentError("Invalid burnin or thin"))
  all(mc -> burnin < length(mc.draws), fit.markov_chains) ||
    throw(ArgumentError("Keep at least one draw per chain"))
  return ((c, mc.saved_sweeps[j], mc.draws[j]) for (c, mc) in enumerate(fit.markov_chains)
          for j in (1+burnin):thin:length(mc.draws))
end

_retained_count(fit,burnin,thin) =
  sum(length(1+burnin:thin:length(mc.draws)) for mc in fit.markov_chains)

function _person_draw(h, i, time)
  _check_time(h, time, :right)
  state = h.initial[i]
  events, episodes = 0, 0
  first_time = missing
  for e in events_for(h, i)
    e.time > time && break
    events += 1
    edge = transition(h.graph, e.transition)
    state = edge.to
    if edge.acquisition
      episodes += 1
      episodes == 1 && (first_time = e.time)
    end
  end
  return (state=state, infectious=state in h.graph.infectious, acquired=episodes > 0,
          events=events, episodes=episodes, first_time=first_time)
end

_summary_end(study::Union{MCMC,InferenceProblem}) = last(study.model.window)

_draw_names(fit::MCMC, p) = keys(fit.problem.priors)
_draw_values(fit::MCMC, p) = _parameter_vector(p, fit.problem.priors)

"""
    history_draws(fit, person; time=stop, burnin=1, thin=1)

One named row per retained draw, with chain and completed sweep, status at
`time`, events and acquisitions up to `time`, and the first acquisition
time (missing if absent). `acquired` counts only episodes that began during
follow-up. For one-pass reports the default time includes all finite
dates. Status outside the observed dates holds the first or last state
fixed. This does not predict future events. Parameter names match the
prior names on a graph or the labels in `summary` for a one-pass fit.
The default drops initialization. With every sweep saved, drop `k`
warmup sweeps and initialization using `burnin=k+1`.
"""
function history_draws(fit::MCMC, person::Integer; time=_summary_end(fit),
                       burnin::Integer=1, thin::Integer=1)
  result = DataFrame(chain=Int[], sweep=Int[], state=Symbol[], infectious=Bool[], acquired=Bool[],
                     events=Int[], episodes=Int[], first_time=Union{Missing,Float64}[],
                     log_posterior=Float64[])
  draws = _retained(fit, burnin, thin)
  params = _draw_names(fit, first(fit.markov_chains).current.parameters)
  columns = Dict(k => Float64[] for k in params)
  for (c, sweep, d) in draws
    row = _person_draw(_stored_history(d), person, time)
    push!(result, (c, sweep, row.state, row.infectious, row.acquired, row.events, row.episodes,
                   row.first_time, sum(d.score)))
    for (k, value) in zip(params, _draw_values(fit, d.parameters))
      push!(columns[k], value)
    end
  end
  for k in params
    name = k
    while name in propertynames(result)
      name = Symbol("parameter_", name)
    end
    result[!, name] = columns[k]
  end
  return result
end

"""
    summary(fit; time=stop, burnin=1, thin=1)

Pool retained histories by person. The estimator is the observed frequency
in saved histories (`:draw`), even when a plan averages over possible paths. Report the probability of acquiring at
least once during follow-up, infectiousness at the specified time, mean
event and episode counts, and the mean first acquisition time conditional
on occurrence. `hidden` identifies the roster selected for path updates.
"""
function Base.summary(fit::MCMC; time=fit.problem.model.window[2],
                      burnin::Integer=1, thin::Integer=1)
  m = fit.problem.model
  _check_time(m, time, :right)
  n = length(m.initial)
  hidden = falses(n)
  hidden[fit.problem.hidden] .= true
  events, episodes, acquired, infectious = zeros(Int, n), zeros(Int, n), zeros(Int, n), zeros(Int, n)
  dates = zeros(n)
  seen = falses(n)
  states = copy(m.initial)
  draws = 0
  # Visit each jump once per draw, regardless of roster size.
  for (_, _, d) in _retained(fit, burnin, thin)
    draws += 1
    fill!(seen, false)
    copyto!(states, m.initial)
    for e in d.history
      e.time > time && break
      i = e.individual
      events[i] += 1
      edge = transition(m.graph, e.transition)
      states[i] = edge.to
      if edge.acquisition
        episodes[i] += 1
        if !seen[i]
          acquired[i] += 1
          dates[i] += e.time
          seen[i] = true
        end
      end
    end
    for i in eachindex(states)
      infectious[i] += states[i] in m.graph.infectious
    end
  end
  conditional = Union{Missing,Float64}[acquired[i] == 0 ? missing : dates[i] / acquired[i] for i in 1:n]
  return DataFrame(individual=1:n, hidden=hidden, estimator=fill(:draw,n), p_acquired=acquired ./ draws,
                   p_infectious=infectious ./ draws, mean_events=events ./ draws,
                   mean_episodes=episodes ./ draws, mean_first_time=conditional)
end

_roster(fit::MCMC) = fit.model.initial

"""
    sample_sources(rng, fit, draw)

Return the origins of each acquisition in a draw that satisfies this study.
A network or genetic fit already contains those links, so the function
copies them without consuming randomness. A marginal fit samples the
missing links conditional on this history and its parameter values.
"""
function sample_sources(rng::AbstractRNG, fit::MCMC{M}, draw::HistoryDraw) where M
  isfinite(logtarget(fit, draw.state)) ||
    throw(ArgumentError("The selected history is incompatible with this study"))
  if M !== ILM
    return copy(draw.sources)
  end
  h = draw.history
  p = _fit_parameters(fit.problem, draw)
  return sample_sources(rng, _draw_model(fit, h), h, p)
end
sample_sources(fit::MCMC, draw::HistoryDraw) = sample_sources(_default_rng(), fit, draw)
