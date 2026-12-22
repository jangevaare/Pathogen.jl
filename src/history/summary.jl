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

_summary_end(fit::MCMC{DiseaseGraph}) = fit.problem.model.window[2]
_summary_end(fit::MCMC{S}) where S<:DiseaseStateSequence = Inf

_draw_names(fit::MCMC{DiseaseGraph}, p) = keys(fit.problem.priors)
_draw_values(fit::MCMC{DiseaseGraph}, p) = _parameter_vector(p, fit.problem.priors)

function _draw_names(fit::MCMC{S}, p) where S<:DiseaseStateSequence
  names = _parameters(p.risk)
  p.substitution === nothing || append!(names, _parameters(p.substitution))
  return Symbol.(names)
end

function _draw_values(fit::MCMC{S}, p) where S<:DiseaseStateSequence
  x = convert(Vector{Float64}, p.risk)
  p.substitution === nothing || append!(x, (getproperty(p.substitution, k)
                                           for k in propertynames(p.substitution)))
  return x
end

# The compact representation has at most one acquisition per person.
# Avoid unpacking every person's dates to read a single trace.
function _person_draw(dates::Events{S}, i, time) where S
  isnan(time) && throw(ArgumentError("Specify a time for the state query"))
  state = state_at(dates, i, time)
  events = 0
  first_time = missing
  for edge in _course(S)
    t = dates[edge.to][i]
    isfinite(t) && t <= time || continue
    events += 1
    edge.acquisition && (first_time = t)
  end
  acquired = !ismissing(first_time)
  return (state=state, infectious=state === State_I, acquired=acquired,
          events=events, episodes=Int(acquired), first_time=first_time)
end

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

_roster(fit::MCMC) = fit.model.initial

"""
    source_probabilities(fit, person; episode=1, burnin=1, thin=1)

Probability of the person's kth acquisition during follow-up and mean
source probabilities conditional on that acquisition. Across histories
the source keys are `(individual, episode_number)` with zero for an initial
episode and `nothing` for an external source. If no retained history has
the requested acquisition, the conditional probabilities are missing.
"""
function source_probabilities(fit::MCMC, i::Integer;
                              episode::Integer=1, burnin::Integer=1, thin::Integer=1)
  checkbounds(_roster(fit), i)
  episode > 0 || throw(ArgumentError("Use a positive episode number"))
  totals = Dict{Union{Nothing,Tuple{Int,Int}},Float64}()
  ordinals = zeros(Int, length(_roster(fit)))
  request = (person=i, episode=episode, ordinals=ordinals)
  draws, count = 0, 0
  for (_, _, d) in _retained(fit, burnin, thin)
    draws += 1
    h, p = d.history, d.parameters
    m = _draw_model(fit, h)
    supported = _each_source(m, h, p, request) do child, logs
      if m isa EpidemicModel{PhyloILM}
        logs = _genetic_source_logs(m, h, p, d.sources, child, logs)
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
function sample_sources(rng::AbstractRNG, fit::MCMC{S,M}, draw::HistoryDraw) where {S,M}
  if M === PhyloILM
    isfinite(sum(replay(fit, draw))) || throw(ArgumentError("Expected a supported phylogenetic draw"))
    return copy(draw.sources)
  end
  h = draw.history
  p = S === DiseaseGraph ? _fit_parameters(fit.problem, draw) : draw.parameters
  return sample_sources(rng, _draw_model(fit, h), h, p)
end
sample_sources(fit::MCMC, draw::HistoryDraw) = sample_sources(_default_rng(), fit, draw)

"""
    sample_sources([rng,] fit, chain, row=length(chain.draws))

Generate a coherent transmission network conditional on a saved
conventional one-pass history and the matching risk parameters.
"""
function sample_sources(rng::AbstractRNG, m::MCMC{S,ILM},
                        mc::MarkovChain{S,ILM}, row::Integer=length(mc.draws)) where S<:DiseaseStateSequence
  d = mc.draws[row]
  h, p = d.history, d.parameters
  links = sample_sources(rng, _draw_model(m, h), h, p)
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
    supported = _each_source(_draw_model(m, h), h, p) do child, options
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
