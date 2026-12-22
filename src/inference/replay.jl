# The compact courses keep their historical conditioning on the first
# finite event and fixed set of observed cases. A hard delay bound contributes
# zero within its support. It is not a fitted report-delay density.
function _course_observation_score(m, events::Events{S}) where S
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

function _parameter_prior(p, reports::_CourseProblem{S,M}) where {S,M}
  prior = logprior(p.risk, reports.risk_priors)
  M === PhyloILM && (prior += logprior(p.substitution, reports.substitution_model_prior))
  return prior
end

function replay(fit::MCMC{S,M}, draw::HistoryDraw; workspace=nothing, incremental::Bool=false) where {S<:DiseaseStateSequence,M}
  h, p = draw.history, draw.parameters
  events = getfield(draw, :history) isa Events ? getfield(draw, :history) : Events{S}(h)
  observation = _course_observation_score(fit, events)
  prior = _parameter_prior(p, fit.problem)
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

# EventExtents give hard support for the recorded case set. In a single
# date conditional, fix the other end of each latent interval as well.
function observation_loglikelihood(h::History, reports::_CourseProblem{S}, ::Nothing, p) where S
  return _course_observation_score(reports, Events{S}(h))
end

function _date_support(reports::_CourseProblem{S}, h, e, limits) where S
  edge = transition(h.graph, e.transition)
  lo, hi = _bounds(e.individual, edge.to, reports.event_extents, reports.event_observations,
                   Events{S}(h))
  return max(lo, first(limits)), min(hi, last(limits))
end

# Additional date and network moves use the general graph target. The
# envelope is a function of the reports and their hard delay bounds,
# independent of the current first and last event dates.
function _report_windows(fit, events::Events{S}) where S
  obs, ee = fit.event_observations, fit.event_extents
  windows = EventWindow[]
  for edge in _course(S), i in eachindex(obs.infection)
    isfinite(events[edge.to][i]) || continue
    lower, upper = if edge.to === State_E
      lo, hi = _onset_bounds(i, ee, obs)
      lo - ee.exposure[2], hi - ee.exposure[1]
    elseif edge.to === State_I
      _onset_bounds(i, ee, obs)
    else
      _removal_report_bounds(i, ee, obs)
    end
    push!(windows, EventWindow(i, edge.name, lower, upper))
  end
  span = isempty(windows) ? (0.0, 1.0) :
         (prevfloat(minimum(w -> w.lower, windows)), maximum(w -> w.upper, windows))
  return span, windows
end

function _course_problem(fit, mc)
  events = getfield(mc.current, :history)
  span, windows = _report_windows(fit, events)
  h = History(events, span)
  # Read the current clock at every proposal, including after a split
  # parameter transition. The sampling dates remain the report dates.
  model = _course_model(fit, h, (substitution=p -> p.substitution,))
  return InferenceProblem(model, fit.problem, nothing,
    mc.current.parameters, fit.problem, collect(eachindex(h.initial)), typemax(Int),
    windows, (), nothing)
end

function _course_schedule(fit::MCMC{S,M}, mc, moves, target=GeneticTarget()) where {S,M}
  isempty(moves) && return nothing
  for move in moves
    move isa WithSources && M !== ILM &&
      throw(ArgumentError("WithSources needs a conventional ILM"))
    (move isa Union{LinkedShift,ReverseTransmission,SubtreeMove,ResampleSources,
                    JointIntroductions,ChangeSharedSource} ||
     move isa PairTimeMove && move.linked) && M === ILM &&
      throw(ArgumentError("This move needs retained links or WithSources"))
    inner = move isa WithSources ? move.move : move
    inner isa ClockShift && M !== PhyloILM &&
      throw(ArgumentError("ClockShift needs a PhyloILM with an estimated clock"))
    inner isa SIRTimeGibbs &&
      throw(ArgumentError("Use SIRTimeGibbs in place of the time standard deviation on a one-pass SIR fit"))
    inner isa Union{ResamplePath,ConditionalPath,UpdateParameters,RateScale,RateGibbs} &&
      throw(ArgumentError("Use extra_moves for dates and sources only. One-pass reports fix the case set."))
  end
  problem = _with_target(_course_problem(fit, mc), target)
  steps = map(enumerate(moves)) do item
    _prepare_move(mc, problem, last(item), first(item))
  end
  return (problem=problem, steps=steps, work=LikelihoodWorkspace(problem.model))
end

function _apply_course_moves(rng, mc::MarkovChain{S,M}, result, schedule) where {S,M}
  schedule === nothing && return result
  draw = first(result)
  problem = schedule.problem
  h = History(getfield(draw, :history), problem.model.window)
  links = M === ILM ? nothing : _episode_links(h, getfield(draw, :sources))
  state = HistoryDraw(h, draw.parameters, links, draw.score)
  for step in schedule.steps
    previous = state.parameters
    state = _apply_step(rng, step, problem, state, schedule.work, 0)
    state.parameters === previous || step.move isa ClockShift ||
      throw(ArgumentError("Only ClockShift may update one-pass parameters in extra_moves"))
  end
  state.history === h && state.parameters === draw.parameters && state.sources == links && return result
  _same_marks(h, state.history) || throw(ArgumentError("One-pass moves must preserve the case set"))
  # Restore the conditional probabilities used by the next compact
  # transition. Retiming can change the weights even for fixed links.
  next, p = state.history, state.parameters
  events = Events{S}(next)
  net, terms = if M === ILM
    nothing, nothing
  else
    by_person = zeros(length(next.initial))
    logp = _source_score(problem.model, next, p, state.sources, by_person)
    isfinite(logp) || error("The resulting one-pass network has zero support")
    TransmissionNetwork(next, state.sources), by_person
  end
  return HistoryDraw(events, p, net, state.score), terms
end
