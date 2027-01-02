"""
    EventWindow(person, transition, lower, upper=lower; occurrence=1)

Require a change of state during a closed interval. Equal endpoints specify
an exact date. The occurrence counts matching changes in this person's path,
in time order. Use `:S => :I`, a triple such as `(:S, :I, :household)`, or
[`AllCauses(:S, :I)`](@ref AllCauses) to include every route.
"""
struct EventWindow
  individual::Int
  transition::_EdgeSelector
  lower::Float64
  upper::Float64
  occurrence::Int
  function EventWindow(individual::Integer, transition::_EdgeSelector, lower::Real,
                       upper::Real=lower; occurrence::Integer=1)
    individual > 0 && occurrence > 0 ||
      throw(ArgumentError("Individual and occurrence must be positive"))
    lo, hi = Float64(lower), Float64(upper)
    isfinite(lo) && isfinite(hi) && lo <= hi ||
      throw(ArgumentError("Invalid $transition window for individual $individual"))
    return new(individual, transition, _time_key(lo), _time_key(hi), occurrence)
  end
end

"""
    EventOccurrence(person, transition, required; occurrence=1)

Require an occurrence, or forbid it with `required=false`. To record exactly
two acquisitions, require the second and forbid the third. Omit both rules
if the number acquired is unknown. Entry conditions do not count as jumps.
"""
struct EventOccurrence
  individual::Int
  transition::_EdgeSelector
  required::Bool
  occurrence::Int
  function EventOccurrence(person::Integer, transition::_EdgeSelector, required::Bool;
                           occurrence::Integer=1)
    person > 0 && occurrence > 0 || throw(ArgumentError("Use a positive person and occurrence"))
    return new(person, transition, required, occurrence)
  end
end

"""
    DurationConstraint(person, first, second, lower, upper=lower;
                       occurrence=1, first_occurrence=occurrence, second_occurrence=occurrence)

Require both events and bound the elapsed time between them. For example,
`DurationConstraint(1, :S => :E, :E => :I, 2, 4)` requires onset two to
four days after exposure. Specify each ordinal separately to relate events
in different episodes. Count across parallel causes with [`AllCauses`](@ref).
"""
struct DurationConstraint
  individual::Int
  first::_EdgeSelector
  second::_EdgeSelector
  lower::Float64
  upper::Float64
  first_occurrence::Int
  second_occurrence::Int
  function DurationConstraint(person::Integer, first::_EdgeSelector, second::_EdgeSelector,
                              lower::Real, upper::Real=lower; occurrence::Integer=1,
                              first_occurrence::Integer=occurrence,
                              second_occurrence::Integer=occurrence)
    person > 0 && first_occurrence > 0 && second_occurrence > 0 ||
      throw(ArgumentError("Use a positive person and event ordinals"))
    first === second && first_occurrence == second_occurrence &&
      throw(ArgumentError("Choose two different events for the duration"))
    lo, hi = Float64(lower), Float64(upper)
    0 <= lo <= hi < Inf || throw(ArgumentError("A duration needs finite nonnegative bounds"))
    return new(person, first, second, lo, hi, first_occurrence, second_occurrence)
  end
end

"""
    UnorderedCaseDates(people, dates)

Record the complete list of people who acquired infection during follow-up
and their exact dates when the assignment is unknown. For example,
`UnorderedCaseDates([1, 2], [1.0, 2.0])` allows either person to be first.
Any other date or any additional case contradicts the records.

Use this as `constraints` for an SI process with distinct dates. Entry
infections are specified by the model's initial states. The data do not
state who infected whom.
"""
struct UnorderedCaseDates
  people::Vector{Int}
  dates::Vector{Float64}
  function UnorderedCaseDates(people, dates)
    ids, times = collect(Int,people), collect(Float64,dates)
    length(ids) == length(times) || throw(DimensionMismatch("Give one date per case"))
    length(ids) >= 2 && allunique(ids) && all(>(0),ids) ||
      throw(ArgumentError("Give at least two distinct case indices"))
    all(isfinite,times) && allunique(times) ||
      throw(ArgumentError("Give distinct finite acquisition dates"))
    return new(sort!(ids),sort!(times))
  end
end

# Projected windows guide date proposals. Retain every restriction when
# passing the evidence to a new problem, including absence of an event.
struct _BoundConstraints{R}
  windows::Vector{EventWindow}
  forbidden::Vector{EventOccurrence}
  durations::Vector{DurationConstraint}
  case_roster::Bool
  # Keep the dates that were reported as well as the possible event
  # dates implied by them. Only the constraints enter the likelihood.
  reports::R
  unordered::Union{Nothing,UnorderedCaseDates}
end

Base.isempty(c::_BoundConstraints) = isempty(c.windows) && isempty(c.forbidden) &&
  isempty(c.durations) && !c.case_roster && c.reports === nothing && c.unordered === nothing

# Rebind the original report or date set, not just the intervals it implies.
function Base.collect(c::_BoundConstraints)
  c.reports === nothing || return [deepcopy(c.reports)]
  c.unordered === nothing || return [deepcopy(c.unordered)]
  return [c.windows; c.forbidden; c.durations]
end

_unordered_dates(problem) = problem.constraints.unordered
_forbidden(c::_BoundConstraints) = c.forbidden
_forbidden(c) = ()
_durations(c::_BoundConstraints) = c.durations
_durations(c) = ()
_has_case_roster(problem) = problem.constraints isa _BoundConstraints && problem.constraints.case_roster
# Binding sorts windows by person, then transition and occurrence. Restrict
# a local proposal to that person's rows without indexing the whole roster.
_window_person(w::EventWindow) = w.individual
_window_person(i::Integer) = i
_window_rows(c,i) = 1:length(c.windows)
_window_rows(c::_BoundConstraints,i) =
  iszero(i) ? (1:length(c.windows)) : searchsorted(c.windows,i;by=_window_person)
_has_constraint(c, i) = any(k -> c.windows[k].individual == i, _window_rows(c,i)) ||
                        any(w -> w.individual == i, _forbidden(c))
_is_acquisition(g, selector) = all(name -> transition(g, name).acquisition, _edge_names(g, selector))

function _bound_selector(g, selector)
  names = _edge_names(g, selector)
  return length(names) == 1 ? only(names) : selector
end

_constraints(model, bound::_BoundConstraints) = _constraints(model, collect(bound))

function _constraints(model, constraints; case_roster=false, reports=nothing, unordered=nothing)
  if constraints isa Union{Tuple,AbstractVector} && length(constraints) == 1 &&
     first(constraints) isa Union{CaseReports,UnorderedCaseDates}
    return _constraints(model, only(constraints))
  end
  graph = model.graph
  windows = Dict{Tuple{Int,_EdgeSelector,Int},Tuple{Float64,Float64}}()
  durations = DurationConstraint[]
  forbidden = EventOccurrence[]
  required = EventOccurrence[]
  for rule in constraints
    rule isa Union{EventWindow,EventOccurrence,DurationConstraint} ||
      throw(ArgumentError("Use EventWindow, EventOccurrence or DurationConstraint for a hard constraint"))
    i = rule.individual
    i <= length(model.initial) || throw(ArgumentError("Unknown individual $i"))
    if rule isa DurationConstraint
      start_ref, stop_ref = _bound_selector(graph, rule.first), _bound_selector(graph, rule.second)
      push!(durations, DurationConstraint(i, start_ref, stop_ref, rule.lower, rule.upper;
            first_occurrence=rule.first_occurrence, second_occurrence=rule.second_occurrence))
      push!(required, EventOccurrence(i, start_ref, true; occurrence=rule.first_occurrence))
      push!(required, EventOccurrence(i, stop_ref, true; occurrence=rule.second_occurrence))
      continue
    end
    name = _bound_selector(graph, rule.transition)
    if rule isa EventOccurrence
      push!(rule.required ? required : forbidden, EventOccurrence(i, name, rule.required;
                                                                occurrence=rule.occurrence))
    else
      model.window[1] <= rule.lower <= rule.upper <= model.window[2] && rule.upper > model.window[1] ||
        throw(ArgumentError("Window for individual $i ($name) outside follow-up"))
      key = (i, name, rule.occurrence)
      haskey(windows, key) && throw(ArgumentError("Duplicate window for individual $i ($name)"))
      windows[key] = (rule.lower, rule.upper)
    end
  end
  for rule in required
    get!(windows, (rule.individual, rule.transition, rule.occurrence), model.window)
  end
  for rule in forbidden, (i, name, ordinal) in keys(windows)
    i == rule.individual && rule.transition === name && ordinal >= rule.occurrence &&
      throw(ArgumentError("Occurrence $(rule.occurrence) of $name is both required and forbidden for person $i"))
  end

  # Tighten the individual windows for initialization. Still check the
  # relationship itself on every path. Two separately feasible dates
  # can describe an impossible latent period.
  for pass in 1:length(durations)+1
    changed = false
    for rule in durations
      first_key = (rule.individual, rule.first, rule.first_occurrence)
      second_key = (rule.individual, rule.second, rule.second_occurrence)
      a, b = windows[first_key]
      c, d = windows[second_key]
      before = (max(a, c-rule.upper), min(b, d-rule.lower))
      after = (max(c, a+rule.lower), min(d, b+rule.upper))
      first(before) <= last(before) && first(after) <= last(after) ||
        throw(ArgumentError("The dates for person $(rule.individual) cannot satisfy the required duration."))
      changed |= before != (a,b) || after != (c,d)
      windows[first_key], windows[second_key] = before, after
    end
    changed || break
  end
  result = [EventWindow(i, name, lo, hi; occurrence=k) for ((i, name, k), (lo, hi)) in windows]
  sort!(result, by=w -> (w.individual, string(w.transition), w.occurrence))
  pinned = Dict{Float64,EventWindow}()
  earliest = model.window[1]
  for (k, w) in enumerate(result)
    i, name = w.individual, w.transition
    w.upper > model.window[1] || throw(ArgumentError("Person $i would have to jump before follow-up."))
    if k > 1 && result[k-1].individual == i && result[k-1].transition === name
      earliest < w.upper || throw(ArgumentError("Contradictory $name windows for individual $i"))
    else
      earliest = model.window[1]
    end
    earliest = max(earliest, w.lower)
    if w.lower == w.upper
      t = _time_key(w.lower)
      if haskey(pinned, t) && model.conditioning !== :first_event
        throw(ArgumentError("Tied exact events at $t including individual $i"))
      end
      pinned[t] = w
    end
  end
  for rule in durations
    if rule.lower == rule.upper && !case_roster && model.conditioning === :fixed
      bounds = windows[(rule.individual, rule.first, rule.first_occurrence)]
      first(bounds) == last(bounds) || throw(ArgumentError(
        "An exact duration with a free date needs known event membership. Supply CaseReports or pin both dates."))
    end
  end
  return _BoundConstraints(result, forbidden, durations, case_roster, reports, unordered)
end

_hidden_pins(problem) = any(w -> w.lower == w.upper && w.individual in problem.hidden,
                            problem.constraints.windows)

_matches_edge(graph, event, name::Symbol) = event.transition === name
_matches_edge(graph, event, selector) = event.transition in _edge_names(graph, selector)

# Most constraints only inspect the date. An index keeps the full event
# out of the return value, including when an occurrence is absent.
function _occurrence_index(h, person, selector, ordinal)
  checkbounds(h.initial, person)
  count = 0
  for k in h.offsets[person]+1:h.offsets[person+1]
    index = h.order[k]
    _matches_edge(h.graph, h.events[index], selector) || continue
    count += 1
    count == ordinal && return index
  end
  return 0
end
_occurrence_index(h, rule) = _occurrence_index(h, rule.individual, rule.transition, rule.occurrence)
_event_at(h, index) = iszero(index) ? nothing : h.events[index]
_occurrence_event(h, args...) = _event_at(h,_occurrence_index(h,args...))

function _duration_indices(h, rule)
  start = _occurrence_index(h, rule.individual, rule.first, rule.first_occurrence)
  stop = _occurrence_index(h, rule.individual, rule.second, rule.second_occurrence)
  return start, stop
end

function _duration_events(h, rule)
  a,b = _duration_indices(h,rule)
  return _event_at(h,a), _event_at(h,b)
end

function _satisfies(h, constraints, person=0)
  if person == 0 && constraints.unordered !== nothing
    # The SI windows below establish case identities. The chronological
    # list must also match the dates exactly, each used once.
    dates = constraints.unordered.dates
    length(h) == length(dates) || return false
    all(k -> h.events[k].time == dates[k], eachindex(dates)) || return false
  end
  for k in _window_rows(constraints,person)
    w = constraints.windows[k]
    person == 0 || w.individual == person || continue
    index = _occurrence_index(h, w)
    index > 0 && w.lower <= h.events[index].time <= w.upper || return false
  end
  for rule in _forbidden(constraints)
    person == 0 || rule.individual == person || continue
    iszero(_occurrence_index(h, rule)) || return false
  end
  for rule in _durations(constraints)
    person == 0 || rule.individual == person || continue
    a,b = _duration_indices(h, rule)
    (iszero(a) || iszero(b)) && return false
    start, stop = h.events[a].time, h.events[b].time
    # Evaluating the bound in date coordinates also recognizes a date
    # computed as onset minus a fixed duration in floating-point arithmetic.
    rule.lower <= stop-start <= rule.upper ||
      stop-rule.upper <= start <= stop-rule.lower ||
      start+rule.lower <= stop <= start+rule.upper || return false
  end
  return true
end

function _event_time_bounds(problem, h, event)
  lower, upper = h.window
  constraints = problem.constraints
  for k in _window_rows(constraints,event.individual)
    w = constraints.windows[k]
    w.individual == event.individual && _matches_edge(h.graph,event,w.transition) || continue
    index = _occurrence_index(h,w)
    index > 0 && h.events[index].id == event.id || continue
    lower = max(lower, w.lower)
    upper = min(upper, w.upper)
  end
  return lower, upper
end

# Use joint bounds only when moving one date. A block translation must
# preserve the gap between linked dates without fixing their old values.
function _duration_bounds(problem, h, event, lower, upper)
  for rule in _durations(problem.constraints)
    rule.individual == event.individual || continue
    start, stop = _duration_events(h, rule)
    if event.id == start.id
      lower, upper = max(lower, stop.time-rule.upper), min(upper, stop.time-rule.lower)
    elseif event.id == stop.id
      lower, upper = max(lower, start.time+rule.lower), min(upper, start.time+rule.upper)
    end
  end
  return lower, upper
end

include("case_reports.jl")
