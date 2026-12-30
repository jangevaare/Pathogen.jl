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

const _SIR_RATE_ERROR = "SIR time updates need finite nonnegative rates"

# Use the same endpoint states and pair table for both date updates.
# A missing date is NaN in the SIR conditional and Inf in the intervals.
function _sir_rates(m::EpidemicModel,e::_SIRDates,p,acquisition,removal,
                    pair=Matrix{Float64}(undef,individuals(e),individuals(e)))
  a = _until_time.(e.infection)
  dates = _CaseDates(a,a,_until_time.(e.removal))
  roles = (;acquisition,onset=acquisition,removal)
  table = _case_rates(m,p,dates,roles,pair)
  r = getproperty(m.rates,acquisition.name)
  if r.pair isa FactorizedRates && !all(isfinite,table.pair)
    throw(ArgumentError(_SIR_RATE_ERROR))
  end
  # Moving an endpoint can add or remove time before the first or after
  # the last jump. The initial and final rosters do not change in a sweep.
  initial, final = _RateSum(), _RateSum()
  for j in eachindex(a)
    a[j] == -Inf && (initial = _add_rate(initial,table.recovery[j]))
    dates.removed[j] == Inf && (final = _add_rate(final,table.recovery[j]))
  end
  at_entry = any(==(-Inf),a)
  for i in eachindex(a)
    a[i] == -Inf && continue
    initial = _add_rate(initial,table.outside[i])
    a[i] == Inf && (final = _add_rate(final,table.outside[i]))
    at_entry || a[i] == Inf || continue
    for j in _candidates(r,i,m.initial)
      a[j] == -Inf && (initial = _add_rate(initial,table.pair[j,i]))
      if a[i] == Inf && dates.removed[j] == Inf
        final = _add_rate(final,table.pair[j,i])
      end
    end
  end
  return merge(table,(;initial,final,conditioning=m.conditioning))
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
  rates = _sir_rates(m, dates, p, acquire, remove, _date_pairs!(work,individuals(h)))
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
  roles = (acquisition=acquire,onset=acquire,removal=remove)
  fixed = _case_model(m,roles,rates)
  # Infectious entry cases can contribute to the first-event normalizer.
  # Ordinary table replay includes those pairs.
  score = if m.conditioning === :fixed || all(==(acquire.from),m.initial)
    _case_score(problem,fixed,next,p,roles,_case_dates(next,roles))
  else
    _candidate(work,_problem_with(problem;model=fixed),next,p)
  end
  score === nothing && error("SIR date conditional produced a history outside support")
  return _accepted(work, _restore_sources(rng, fixed, next, p, score))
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
