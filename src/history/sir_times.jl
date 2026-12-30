# The optimized calculation needs two exits, one infectious state and
# time-independent pair contributions. Determine the roles from the
# edges, independently of the names or declaration order.
function _sir_edges(g)
  if length(g.states) == 3 && length(g.transitions) == 2
    a, b = g.transitions
    if b.acquisition
      a, b = b, a
    end
    if a.acquisition && !b.acquisition && a.to === b.from && a.from !== b.to &&
       length(g.infectious) == 1 && a.to in g.infectious
      return a, b
    end
  end
  throw(ArgumentError("SIRTimeGibbs requires a single acquisition followed by removal"))
end

# The dense SIR sweep reads two dates per person. This private scratch
# space is discarded at the end of a sweep. Histories and links alone
# carry information between sweeps. Negative infinity denotes a stage
# reached before follow-up and NaN one never reached during follow-up.
struct _SIRDates
  infection::Vector{Float64}
  removal::Vector{Float64}
end
individuals(dates::_SIRDates) = length(dates.infection)

# Local callbacks are evaluated with the recipient susceptible and the
# donor infectious, including pairs inactive at the current dates.
function _sir_rates(m::EpidemicModel, e::_SIRDates, p, acquisition, removal)
  r = getproperty(m.rates, acquisition.name)
  exit = getproperty(m.rates, removal.name)
  states = fill(acquisition.from, individuals(e))
  infectious = fill(acquisition.to, length(states))
  spark(i) = _individual_rate(r.external, p, m.population, i, states, 1)
  recover(i) = _individual_rate(exit, p, m.population, i, infectious, 1)
  candidates(i) = _candidates(r, i, states)
  function contribution(i, j, scale)
    states[j] = acquisition.to
    value = _pair_rate(r.pair, p, m.population, i, j, states, 1)
    states[j] = acquisition.from
    return value
  end
  return _sir_table(e, spark, recover, i -> nothing, candidates, contribution, m.conditioning)
end

struct _SIRBounds
  infection::Vector{Tuple{Float64,Float64}}
  removal::Vector{Tuple{Float64,Float64}}
end

_onset_bounds(i, limits::_SIRBounds, ::Nothing) = limits.infection[i]
_removal_report_bounds(i, limits::_SIRBounds, ::Nothing) = limits.removal[i]

function _sir_dates(problem, h, acquisition)
  infection = [s === acquisition.from ? NaN : -Inf for s in h.initial]
  removal = [s in (acquisition.from, acquisition.to) ? NaN : -Inf for s in h.initial]
  dates = _SIRDates(infection, removal)
  limits = _SIRBounds(fill(h.window, individuals(h)), fill(h.window, individuals(h)))
  hidden = BitSet(problem.hidden)
  for event in h
    i, t = event.individual, event.time
    bounds = i in hidden ? _event_time_bounds(problem, h, event) : (t, t)
    if event.transition === acquisition.name
      dates.infection[i] = t
      limits.infection[i] = bounds
    else
      dates.removal[i] = t
      limits.removal[i] = bounds
    end
  end
  return dates, limits
end

_move_kind(::SIRTimeGibbs, problem) = :sweep

function apply_move(rng, move::SIRTimeGibbs, problem, draw, work)
  m, h, p = problem.model, draw.history, draw.parameters
  m isa EpidemicModel{TNILM} && m.tnprior === nothing ||
    throw(ArgumentError("SIRTimeGibbs needs a TNILM without a network prior or temporary sources"))
  problem.law === nothing && isempty(m.changes) && _has_local_rates(m) ||
    throw(ArgumentError("SIRTimeGibbs supports local constant rates and hard event windows only"))
  isempty(_durations(problem.constraints)) ||
    throw(ArgumentError("Use general date moves for linked duration bounds"))
  allunique(e.time for e in h) || throw(ArgumentError("Use distinct event dates with SIRTimeGibbs"))
  acquire, remove = _sir_edges(m.graph)
  dates, limits = _sir_dates(problem, h, acquire)
  rates = _sir_rates(m, dates, p, acquire, remove)
  # Only an infectious entry can transmit before a dated acquisition.
  network = TransmissionNetwork(h, draw.sources; initial=h.initial .== acquire.to)
  infections = findall(isfinite, dates.infection)
  removals = shuffle!(rng, findall(isfinite, dates.removal))
  bounds = (event_extents=limits, event_observations=nothing)
  _sir_sweep!(rng, move, bounds, dates, network, rates, infections, removals; strict=true)
  jumps = map(h.events) do e
    times = e.transition === acquire.name ? dates.infection : dates.removal
    Event(e.id, e.individual, e.transition, times[e.individual])
  end
  next = History(m.graph, h.initial, h.window, jumps)
  # Reversals use the incident parents internally. Refresh all assignments
  # conditional on the final dates before returning the complete state.
  score = _candidate(work, problem, next, p)
  score === nothing && error("SIR date conditional produced a history outside support")
  return _accepted(work, _restore_sources(rng, m, next, p, score))
end

# Report the first scientific assumption that prevents this shortcut.
# Naming a jump 'infection' gives no information about its rate or role.
function _sir_exclusion(problem)
  m = problem.model
  roles = _one_pass_edges(m.graph)
  (roles !== nothing && roles.onset === roles.acquisition && roles.removal !== nothing) ||
    return "SIR date updates need one acquisition followed by removal."
  m isa EpidemicModel{PhyloILM} && return "Sequence evidence depends on the dates and parents together."
  _decomposed(m) || return "SIR date updates need separate rates for each possible source."
  m.tnprior === nothing || return "A network prior changes the distribution of the parent assignments."
  isempty(m.changes) && _has_local_rates(m) || return "SIR date updates need local, time-independent rates."
  problem.law === nothing || return "SIR date updates support hard bounds alone."
  isempty(_durations(problem.constraints)) || return "The dates have an additional elapsed-time constraint."
  pinned = [w.lower for w in problem.constraints.windows if w.lower == w.upper]
  allunique(pinned) || return "The recorded events include simultaneous dates."
  return nothing
end

# Both the exact SIR and the general case-date passes use one dense
# Float64 pair table per chain. Explicit schedules can opt into larger ones.
_sir_table_bytes(problem) = sizeof(Float64) * length(problem.model.initial)^2
_date_table_fits(problem) = _sir_table_bytes(problem) <= 64 * 1024^2
_can_use_sir(problem) = _sir_exclusion(problem) === nothing
