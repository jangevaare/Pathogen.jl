function _retained(fit, burnin, thin)
  isempty(fit.markov_chains) && throw(ArgumentError("Start a chain first"))
  burnin >= 0 && thin > 0 || throw(ArgumentError("Invalid burnin or thin"))
  all(mc -> burnin < length(mc.draws), fit.markov_chains) ||
    throw(ArgumentError("Keep at least one draw per chain"))
  return ((c, mc.saved_sweeps[j], mc.draws[j]) for (c, mc) in enumerate(fit.markov_chains)
          for j in (1+burnin):thin:length(mc.draws))
end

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

"""
    history_draws(fit, person; time=stop, burnin=1, thin=1)

One named row per retained draw, with chain and completed sweep, status at
`time`, events and acquisitions up to `time`, and the first acquisition
time (missing if absent). `acquired` counts only episodes that began during
follow-up. Estimated parameters use their prior names. The default drops
the initialization row. To discard `k` warmup sweeps use `burnin=k+1`.
"""
function history_draws(fit::MCMC{DiseaseGraph}, person::Integer;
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
function Base.summary(fit::MCMC{DiseaseGraph}; time=fit.problem.model.window[2],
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
  return DataFrame(individual=1:n, hidden=hidden, p_acquired=acquired ./ draws,
                   p_infectious=infectious ./ draws, mean_events=events ./ draws,
                   mean_episodes=episodes ./ draws, mean_first_time=conditional)
end

"""
    source_probabilities(fit, person; episode=1, burnin=1, thin=1)

Probability of the person's kth acquisition during follow-up and mean
source probabilities conditional on that acquisition. Across histories
the source keys are `(individual, episode_number)` with zero for an initial
episode and `nothing` for an external source. If no retained history has
the requested acquisition, the conditional probabilities are missing.
"""
function source_probabilities(fit::MCMC{DiseaseGraph}, i::Integer;
                              episode::Integer=1, burnin::Integer=1, thin::Integer=1)
  m = fit.problem.model
  _require_sources(m)
  checkbounds(m.initial, i)
  episode > 0 || throw(ArgumentError("Use a positive episode number"))
  totals = Dict{Union{Nothing,Tuple{Int,Int}},Float64}()
  ordinals = zeros(Int, length(m.initial))
  request = (person=i, episode=episode, ordinals=ordinals)
  draws, count = 0, 0
  for (_, _, d) in _retained(fit, burnin, thin)
    draws += 1
    supported = _each_source(m, d.history, d.parameters, request) do child, logs
      if m isa EpidemicModel{PhyloILM}
        logs = _genetic_source_logs(m, d.history, d.parameters, d.sources, child, logs)
      end
      for (source, logweight) in logs
        key = source === nothing ? nothing : (source.individual, ordinals[source.individual])
        totals[key] = get(totals, key, 0.0) + exp(logweight)
      end
      return true
    end
    supported || throw(ArgumentError("No supported source for the requested acquisition"))
    count += ordinals[i] == episode
  end
  for k in keys(totals)
    totals[k] /= count
  end
  return (occurrence=count/draws, probabilities=count == 0 ? missing : totals)
end

"""Draw sources using the fit's fixed inputs and the draw's estimated parameters."""
function sample_sources(rng::AbstractRNG, fit::MCMC{DiseaseGraph}, draw::HistoryDraw)
  if fit.problem.model isa EpidemicModel{PhyloILM}
    isfinite(sum(replay(fit, draw))) || throw(ArgumentError("Expected a supported phylogenetic draw"))
    return copy(draw.sources)
  end
  return sample_sources(rng, fit.problem.model, draw.history, _fit_parameters(fit.problem, draw))
end
sample_sources(fit::MCMC{DiseaseGraph}, draw::HistoryDraw) = sample_sources(_default_rng(), fit, draw)
