const _ReportDelays = Union{Tuple{Float64,Float64},Vector{Tuple{Float64,Float64}}}

"""
    CaseReports(onsets; delay=(0, 0), latency=nothing, removals=nothing, removal_delay=(0, 0))

Describe a one-pass case series using report dates in roster order. A date
requires that event. Use `nothing` for a known absence during follow-up
and `missing` for an unknown status. An infection already present at entry
needs no onset report. For a latent entry the exposure date is unknown and
only the subsequent onset can be observed.

Use a common pair of bounds for `delay` and `removal_delay`, or pass a
vector of pairs in roster order to either keyword. For example,
`CaseReports([8, 12]; delay=[(0, 3), (0, 4)])` places the first onset
between days 5 and 8 and the second between days 8 and 12. Supply one
pair per individual, including placeholders such as `(0, 0)` for rows
without a date. The bounds for these rows have no effect.

Pass the result as `constraints` to [`InferenceProblem`](@ref). Only the
specified bounds constrain the dates. They contribute no reporting density.
Read the original records from `problem.case_reports`. This is a snapshot
of the reports at binding, or `nothing` if the study used other constraints.
Use [`DelayedReports`](@ref) to model detection, delay probabilities and silence.

```julia
cases = CaseReports([10.0, nothing]; delay=(0, 2), latency=(2, 4),
                    removals=[15.0, nothing], removal_delay=(0, 1))
```

The first onset was between days 8 and 10. Exposure was two to four days
before that onset. Removal was between days 14 and 15, and cannot precede
the recorded onset report. The second person had no new infection.
For a process with removal, omitting `removals` leaves removal status
unknown. If conditioning on the first event, provide a complete roster.
"""
struct CaseReports{O,R}
  onsets::O
  delay::_ReportDelays
  latency::Union{Nothing,Tuple{Float64,Float64}}
  removals::R
  removal_delay::_ReportDelays
end

function _delay_bounds(interval)
  length(interval) == 2 || throw(ArgumentError("Give a lower and an upper delay"))
  lower, upper = Float64.(interval)
  0 <= lower <= upper < Inf || throw(ArgumentError("Use ordered finite nonnegative delay bounds"))
  return lower, upper
end

# A vector of two numbers is also a single interval. A vector of pairs
# supplies the bounds for each roster entry, including unobserved ones.
function _report_delays(bounds, n)
  if bounds isa AbstractVector && (eltype(bounds) <: Tuple || any(x -> x isa Tuple, bounds))
    length(bounds) == n || throw(DimensionMismatch("Give one pair of delay bounds per person"))
    all(x -> x isa Tuple{Real,Real}, bounds) ||
      throw(ArgumentError("Each delay must be a pair of numbers"))
    return Tuple{Float64,Float64}[_delay_bounds(interval) for interval in bounds]
  end
  return _delay_bounds(bounds)
end

_report_delay(bounds::Tuple, i) = bounds
_report_delay(bounds::AbstractVector, i) = bounds[i]

function CaseReports(onsets; delay=(0, 0), latency=nothing, removals=nothing, removal_delay=(0, 0))
  dates = collect(onsets)
  exits = removals === nothing ? nothing : collect(removals)
  exits === nothing || length(exits) == length(dates) ||
    throw(DimensionMismatch("Give one onset and removal status per person"))
  for dateset in (dates, exits)
    dateset === nothing && continue
    all(t -> ismissing(t) || t === nothing || (t isa Real && isfinite(t)), dateset) ||
      throw(ArgumentError("Use a finite report date, nothing for absence, or missing for unknown status"))
  end
  gap = latency === nothing ? nothing : _delay_bounds(latency)
  return CaseReports(dates, _report_delays(delay, length(dates)), gap, exits,
                     _report_delays(removal_delay, length(dates)))
end

function _report_window(model, person, edge, date, delay; earliest=model.window[1])
  lower = max(model.window[1], earliest, date-last(delay))
  upper = min(model.window[2], date-first(delay))
  return EventWindow(person, edge.name, lower, upper)
end

function _constraints(model, reports::CaseReports)
  roles = _one_pass_edges(model.graph)
  roles === nothing && throw(ArgumentError("Use CaseReports with a one-pass disease process"))
  length(reports.onsets) == length(model.initial) ||
    throw(DimensionMismatch("Give one onset status per person"))
  acquisition, onset, removal = roles
  reports.latency !== nothing && acquisition == onset &&
    throw(ArgumentError("A latency interval requires a latent stage"))
  reports.removals !== nothing && removal === nothing &&
    throw(ArgumentError("This process has no removal transition"))
  constraints = Union{EventWindow,DurationConstraint,EventOccurrence}[]
  complete = true
  for (i, entry) in enumerate(model.initial)
    date = reports.onsets[i]
    susceptible = entry === acquisition.from
    entered_before_onset = susceptible || entry === onset.from
    if !entered_before_onset
      date isa Real && throw(ArgumentError("Person $i was already past onset at entry"))
    elseif ismissing(date)
      complete = false
    elseif date === nothing
      push!(constraints, EventOccurrence(i, onset.name, false))
      if susceptible && acquisition != onset
        push!(constraints, EventOccurrence(i, acquisition.name, false))
      end
    else
      push!(constraints, _report_window(model, i, onset, date, _report_delay(reports.delay, i)))
      if susceptible && acquisition != onset
        latency = something(reports.latency, (0.0, model.window[2]-model.window[1]))
        push!(constraints, DurationConstraint(i, acquisition.name, onset.name, latency...))
      end
    end
    removal === nothing && continue
    exit = reports.removals === nothing ? missing : reports.removals[i]
    if entry === removal.to || (entered_before_onset && date === nothing)
      exit isa Real && throw(ArgumentError("Removal is unreachable for person $i"))
    elseif ismissing(exit)
      complete = false
    elseif exit === nothing
      push!(constraints, EventOccurrence(i, removal.name, false))
    else
      bound = date isa Real ? date : first(model.window)
      delay = _report_delay(reports.removal_delay, i)
      push!(constraints, _report_window(model, i, removal, exit, delay; earliest=bound))
    end
  end
  model.conditioning === :first_event && !complete && throw(ArgumentError(
    "First-event conditioning requires known event membership. Specify each status or use fixed follow-up."))
  if reports.latency == (0.0, 0.0) && model.conditioning === :fixed
    throw(ArgumentError("Use first-event conditioning for simultaneous exposure and onset in a case series."))
  end
  return _constraints(model, constraints; case_roster=complete, reports=deepcopy(reports))
end

function _constraints(model, records::UnorderedCaseDates)
  roles = _one_pass_edges(model.graph)
  roles !== nothing && roles.acquisition === roles.onset && roles.removal === nothing ||
    throw(ArgumentError("UnorderedCaseDates requires an SI process"))
  edge = roles.acquisition
  cases = UnorderedCaseDates(records.people, records.dates)
  all(i -> i in eachindex(model.initial) && model.initial[i] === edge.from, cases.people) ||
    throw(ArgumentError("Every case must be susceptible at entry"))
  first(model.window) < first(cases.dates) && last(cases.dates) <= last(model.window) ||
    throw(ArgumentError("The acquisition dates must fall within follow-up"))
  rules = Union{EventWindow,EventOccurrence}[]
  for (i,entry) in enumerate(model.initial)
    entry === edge.from || continue
    if i in cases.people
      push!(rules,EventWindow(i,edge.name,first(cases.dates),last(cases.dates)))
    else
      push!(rules,EventOccurrence(i,edge.name,false))
    end
  end
  return _constraints(model, rules; case_roster=true, unordered=cases)
end

# Each matching of people to dates has proposal probability 1/n!.
# Importance sampling needs this probability even when starting MCMC does not.
function _unordered_proposal(rng, model, cases)
  edge = _one_pass_edges(model.graph).acquisition
  people = shuffle(rng,cases.people)
  events = [Event(i,edge.name,t) for (i,t) in zip(people,cases.dates)]
  return (history=History(model,events), logdensity=-sum(log,eachindex(people)))
end

# Draw the reported dates first, then draw exposure given onset. A zero
# latent period simply copies that date and adds no proposal density.
# MCMC uses the history only. Importance sampling also needs its density.
function _case_proposal(rng, problem)
  model = problem.model
  cases = _unordered_dates(problem)
  cases === nothing || return _unordered_proposal(rng,model,cases)
  roles = _one_pass_edges(model.graph)
  fixed = problem.evidence.fixed_paths
  events = fixed === nothing ? Event[] : copy(fixed.events)
  logdensity = 0.0
  durations = Dict(rule.individual => rule for rule in _durations(problem.constraints))
  for w in problem.constraints.windows
    w.individual in problem.hidden || continue
    rule = get(durations, w.individual, nothing)
    rule !== nothing && w.transition === rule.first && continue
    bounds = (w.lower, w.upper)
    time = _particle_time(rng, bounds)
    time > first(model.window) || return nothing
    logdensity += _date_logdensity(bounds)
    push!(events, Event(w.individual, w.transition, time))
    if rule !== nothing && w.transition === roles.onset.name
      interval = (max(first(model.window), time-rule.upper), time-rule.lower)
      first(interval) <= last(interval) || return nothing
      exposure = _particle_time(rng, interval)
      exposure > first(model.window) || return nothing
      logdensity += _date_logdensity(interval)
      push!(events, Event(w.individual, roles.acquisition.name, exposure))
    end
  end
  ties = model.conditioning === :first_event ? :course : :reject
  history = try
    History(model, events; ties=ties)
  catch error
    error isa ArgumentError || rethrow()
    return nothing
  end
  _satisfies(history, problem.constraints) || return nothing
  return (; history, logdensity)
end

function _case_start(rng, problem)
  proposal = _case_proposal(rng, problem)
  return proposal === nothing ? nothing : proposal.history
end
