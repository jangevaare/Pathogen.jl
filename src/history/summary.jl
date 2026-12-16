function _retained(fit, burnin, thin)
  isempty(fit.markov_chains) && throw(ArgumentError("Start a chain first"))
  burnin >= 0 && thin > 0 || throw(ArgumentError("Invalid burnin or thin"))
  all(mc -> burnin < length(mc.draws), fit.markov_chains) ||
    throw(ArgumentError("Keep at least one draw per chain"))
  return ((c, j-1, mc.draws[j]) for (c, mc) in enumerate(fit.markov_chains)
          for j in (1+burnin):thin:length(mc.draws))
end

function _person_draw(h, i, time)
  state = state_at(h, i, time)
  events, episodes = 0, 0
  first_time = missing
  for e in events_for(h, i)
    e.time > time && break
    events += 1
    if transition(h.graph, e.transition).acquisition
      episodes += 1
      episodes == 1 && (first_time = e.time)
    end
  end
  return (state=state, infectious=state in h.graph.infectious, acquired=episodes > 0,
          events=events, episodes=episodes, first_time=first_time)
end

"""
    history_draws(fit, person; time=stop, burnin=1, thin=1)

One named row per retained draw, with chain and completed sweep, status at
`time`, events and acquisitions up to `time`, and the first acquisition
time (missing if absent). `acquired` counts only episodes that began during
follow-up. Estimated parameters use their prior names. The default drops
the initialization row. To discard `k` warmup sweeps use `burnin=k+1`.
"""
function history_draws(fit::HistoryMCMC, person::Integer;
                       time=fit.problem.model.window[2], burnin::Integer=1, thin::Integer=1)
  result = DataFrame(chain=Int[], sweep=Int[], state=Symbol[], infectious=Bool[], acquired=Bool[],
                     events=Int[], episodes=Int[], first_time=Union{Missing,Float64}[],
                     log_posterior=Float64[])
  params = keys(fit.problem.priors)
  columns = Dict(k => Float64[] for k in params)
  for (c, sweep, d) in _retained(fit, burnin, thin)
    row = _person_draw(d.history, person, time)
    push!(result, (c, sweep, row.state, row.infectious, row.acquired, row.events, row.episodes,
                   row.first_time, sum(d.score)))
    for k in params
      push!(columns[k], getproperty(d.parameters, k))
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

Pool retained histories by person. Report the probability of acquiring at
least once during follow-up, infectiousness at the specified time, mean
event and episode counts, and the mean first acquisition time conditional
on occurrence. `hidden` identifies the roster selected for path updates.
"""
function Base.summary(fit::HistoryMCMC; time=fit.problem.model.window[2],
                      burnin::Integer=1, thin::Integer=1)
  result = DataFrame(individual=Int[], hidden=Bool[], p_acquired=Float64[], p_infectious=Float64[],
                     mean_events=Float64[], mean_episodes=Float64[], mean_first_time=Union{Missing,Float64}[])
  for i in eachindex(fit.problem.model.initial)
    n, acquired, infectious, events, episodes = 0, 0, 0, 0, 0
    total_time = 0.0
    for (_, _, d) in _retained(fit, burnin, thin)
      x = _person_draw(d.history, i, time)
      n += 1
      acquired += x.acquired
      infectious += x.infectious
      episodes += x.episodes
      events += x.events
      x.acquired && (total_time += x.first_time)
    end
    push!(result, (i, i in fit.problem.hidden, acquired / n, infectious / n, events / n, episodes / n,
                   acquired == 0 ? missing : total_time / acquired))
  end
  return result
end

function _episode_key(h, source::Episode)
  source.id == 0 && return (source.individual, 0)
  ordinal = 0
  for e in acquisitions(h, source.individual)
    ordinal += 1
    e.id == source.id && return (source.individual, ordinal)
  end
  throw(ArgumentError("Unknown source episode"))
end
_episode_key(h, ::Nothing) = nothing

"""
    source_probabilities(fit, person; episode=1, burnin=1, thin=1)

Probability of the person's kth acquisition during follow-up and mean
source probabilities conditional on that acquisition. Across histories
the source keys are `(individual, episode_number)` with zero for an initial
episode and `nothing` for an external source. If no retained history has
the requested acquisition, the conditional probabilities are missing.
"""
function source_probabilities(fit::HistoryMCMC, i::Integer;
                              episode::Integer=1, burnin::Integer=1, thin::Integer=1)
  m = fit.problem.model
  _require_sources(m)
  episode > 0 || throw(ArgumentError("Use a positive episode number"))
  totals = Dict{Union{Nothing,Tuple{Int,Int}},Float64}()
  draws, count = 0, 0
  for (_, _, d) in _retained(fit, burnin, thin)
    draws += 1
    h = d.history
    ordinal = 0
    for e in acquisitions(h, i)
      ordinal += 1
      ordinal == episode || continue
      count += 1
      weights = source_probabilities(m, h, d.parameters)[Episode(i, e.id)]
      for (source, probability) in weights
        key = _episode_key(h, source)
        totals[key] = get(totals, key, 0.0) + probability
      end
      break
    end
  end
  for k in keys(totals)
    totals[k] /= count
  end
  return (occurrence=count/draws, probabilities=count == 0 ? missing : totals)
end

sample_sources(rng::AbstractRNG, fit::HistoryMCMC, draw::HistoryDraw) =
  sample_sources(rng, fit.problem.model, draw.history, draw.parameters)
sample_sources(fit::HistoryMCMC, draw::HistoryDraw) = sample_sources(_default_rng(), fit, draw)
