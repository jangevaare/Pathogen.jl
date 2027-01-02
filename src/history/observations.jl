"""
    VisitSchedule(visits; positive_states=[:I], sensitivity=1.0,
                  specificity=1.0, missed=0.0)

Test individuals at `(individual, time)` pairs using their state after any
transition at the visit time. Results are aligned to the supplied visits.
`true` is positive, `false` is negative, and `missing` is a missed visit.
Omit individuals or times with no scheduled coverage.

Sensitivity, specificity, and the probability of missing a visit may each be
a constant or a callable `(individual, time, parameters) -> probability`.
Attendance is conditionally independent of the disease history given these
inputs. To condition on a known attendance pattern, pass a Boolean vector
as `missed`, with `true` for each missed visit. A missed visit then has log
likelihood zero. Test results are independent given the history and parameters.
"""
struct VisitSchedule{S,C,M}
  visits::Vector{Tuple{Int,Float64}}
  positive_states::Set{Symbol}
  sensitivity::S
  specificity::C
  missed::M
end

function VisitSchedule(visits; positive_states=[:I], sensitivity=1.0,
                       specificity=1.0, missed=0.0)
  schedule = Tuple{Int,Float64}[(i, t) for (i, t) in visits]
  for (i, t) in schedule
    i > 0 && isfinite(t) || throw(ArgumentError("each visit needs a positive individual index and finite time"))
  end
  if missed isa AbstractVector{Bool}
    length(missed) == length(schedule) || throw(ArgumentError("attendance must match the visit schedule"))
    missed = collect(missed)
  end
  return VisitSchedule(schedule, Set{Symbol}(positive_states), sensitivity, specificity, missed)
end

_observation_value(value::Real, args...) = value
_observation_value(callback, args...) = callback(args...)

function _observation_probability(value)
  value isa Real && 0 <= value <= 1 || throw(ArgumentError("observation probabilities must be between zero and one"))
  return value
end

function _check_visits(h::History, law::VisitSchedule)
  all(state -> state in h.graph.states, law.positive_states) ||
    throw(ArgumentError("a test's positive state is missing from the disease graph"))
  for (i, t) in law.visits
    i <= length(h.initial) && h.window[1] <= t <= h.window[2] ||
      throw(ArgumentError("visit lies outside the history roster or follow-up"))
  end
  return nothing
end

function _missed_probability(law::VisitSchedule, k, individual, time, parameters)
  missed = law.missed
  missed isa AbstractVector{Bool} && return missed[k]
  return _observation_probability(_observation_value(missed, individual, time, parameters))
end

function _test_accuracy(h::History, law::VisitSchedule, individual, time, parameters)
  return _test_accuracy(state_at(h, individual, time), law, individual, time, parameters)
end

function _test_accuracy(state::Symbol, law::VisitSchedule, individual, time, parameters)
  positive_state = state in law.positive_states
  accuracy = positive_state ? law.sensitivity : law.specificity
  return positive_state, _observation_probability(_observation_value(accuracy, individual, time, parameters))
end

_observation_draw(rng::AbstractRNG, p) = p == 1 || (p > 0 && rand(rng) < p)

function observe(rng::AbstractRNG, h::History, law::VisitSchedule, parameters=NamedTuple())
  _check_visits(h, law)
  data = Vector{Union{Missing,Bool}}(undef, length(law.visits))
  for (k, (i, t)) in enumerate(law.visits)
    if _observation_draw(rng, _missed_probability(law, k, i, t, parameters))
      data[k] = missing
    else
      positive_state, accuracy = _test_accuracy(h, law, i, t, parameters)
      data[k] = _observation_draw(rng, accuracy) == positive_state
    end
  end
  return data
end

"""
    observation_loglikelihood(history, law, data, parameters=NamedTuple())

Return the observation log probability or log density conditional on the
history and parameters. Data outside the law's support have score `-Inf`.
"""
function observation_loglikelihood(h::History, law::VisitSchedule, data::AbstractVector,
                                   parameters=NamedTuple())
  _check_visits(h, law)
  length(data) == length(law.visits) || return -Inf
  score = 0.0
  for (k, (i, t)) in enumerate(law.visits)
    score += _visit_logprob(law, data, k, state_at(h, i, t), parameters)
  end
  return score
end

# Local contribution at a right-continuous state. The same factor appears
# in full replay and the forward messages for a conditional path.
function _visit_logprob(law::VisitSchedule, data, k, state, p)
  i, t = law.visits[k]
  result = data[k]
  missed = _missed_probability(law, k, i, t, p)
  ismissing(result) && return iszero(missed) ? -Inf : log(missed)
  result isa Bool && missed < 1 || return -Inf
  positive, accuracy = _test_accuracy(state, law, i, t, p)
  return log1p(-missed) + (result == positive ? log(accuracy) : log1p(-accuracy))
end

"""
    Report(individual, time; occurrence=0)

An observed report containing a roster index and a report time. The onset
transition and its time are latent. For recurrent reporting, `occurrence`
identifies the onset by its ordinal among this person's qualifying onsets.
Zero means the association is unknown.
"""
struct Report
  individual::Int
  time::Float64
  occurrence::Int

  function Report(i::Integer, time::Real, occurrence::Integer)
    i > 0 && isfinite(Float64(time)) && occurrence >= 0 ||
      throw(ArgumentError("Invalid report or onset ordinal"))
    return new(i, time, occurrence)
  end
end
Report(i::Integer, time::Real; occurrence::Integer=0) = Report(i, time, occurrence)

"""
    DelayedReports(transitions, coverage; delay, detection=1.0,
                   suppress_on=Symbol[], force=false, recurrent=false)

Use a state pair, a cause triple, an explicit [`AllCauses`](@ref) selector,
or a collection of these selectors. Each selected onset can yield at most one report, independently given
the history. The default selects the first matching onset per person.
With `recurrent=true`, select every such onset and include the onset
ordinal in simulated reports. Reports without ordinals are scored by
summing over their possible one-to-one associations. This calculation
drops assignments that cannot explain earlier reports. Its worst-case
cost is exponential in the number of unlabelled reports per person.
An entry state alone does not generate a report.
`coverage` maps individual indices to collections of `(start, stop)` intervals
inside process follow-up. Missing keys or empty collections mean no coverage.
Overlapping intervals are treated as a union.

`delay` is a nonnegative continuous or integer delay distribution, and `detection` is a
probability of attempting a report. Either may be a callable
`(history, onset, parameters) -> value`, for example to vary ascertainment by
severity or a covariate. A report is observed if its time lies in coverage
and precedes the individual's first subsequent `suppress_on` transition.
Callbacks see the same canonical IDs as [`CallbackObservation`](@ref).
With `force=true`, the delay law is conditioned on occurring before that
transition when present. Detection and coverage still apply. If the required
conditioning has zero mass for a detectable onset, generation raises an
error and scoring returns `-Inf`.

With onset `u`, detection probability `π`, delay CDF `F`, coverage `[u, T]`,
and no suppression, silence has probability `1 - π * F(T - u)`. Late entry,
coverage gaps, or suppression reduce the chance of observing a report.
Data are a vector of [`Report`](@ref)s. No report, a report outside coverage,
and no onset can all give the same recorded data. The law assumes no
false-positive reports and receives no transmission sources.
"""
struct DelayedReports{D,P}
  transitions::Set{_EdgeSelector}
  coverage::Dict{Int,Vector{Tuple{Float64,Float64}}}
  delay::D
  detection::P
  suppress_on::Set{_EdgeSelector}
  force::Bool
  recurrent::Bool
end

_report_selectors(names) = Set{_EdgeSelector}(names)
_report_selectors(name::_EdgeSelector) = Set{_EdgeSelector}((name,))

function _report_marks(graph, selectors)
  return Set{Symbol}(name for selector in selectors for name in _edge_names(graph, selector))
end

function DelayedReports(transitions, coverage; delay, detection=1.0,
                        suppress_on=Symbol[], force::Bool=false, recurrent::Bool=false)
  windows = Dict{Int,Vector{Tuple{Float64,Float64}}}()
  for (individual, intervals) in coverage
    individual > 0 || throw(ArgumentError("coverage needs a positive individual index"))
    sorted = sort!(Tuple{Float64,Float64}[(a, b) for (a, b) in intervals])
    merged = Tuple{Float64,Float64}[]
    for (a, b) in sorted
      isfinite(a) && isfinite(b) && a < b ||
        throw(ArgumentError("coverage intervals must be finite and have positive length"))
      if isempty(merged) || a > last(merged)[2]
        push!(merged, (a, b))
      else
        lower, upper = last(merged)
        merged[end] = (lower, max(b, upper))
      end
    end
    windows[individual] = merged
  end
  return DelayedReports(_report_selectors(transitions), windows, delay, detection,
                        _report_selectors(suppress_on), force, recurrent)
end

function _check_reporting(h::History, law::DelayedReports)
  for (i, intervals) in law.coverage
    i <= length(h.initial) || throw(ArgumentError("coverage lies outside the history roster"))
    for (a, b) in intervals
      h.window[1] <= a && b <= h.window[2] ||
        throw(ArgumentError("coverage lies outside process follow-up"))
    end
  end
  return nothing
end

function _report_onsets(h::History, law::DelayedReports, person=0)
  # A single-person score is evaluated only after validating the full law.
  person == 0 && _check_reporting(h, law)
  reported = _report_marks(h.graph, law.transitions)
  suppressed = _report_marks(h.graph, law.suppress_on)
  events = person == 0 ? h : events_for(h, person)
  onsets = Tuple{Event,Float64,Int}[]
  pending = Dict{Int,Vector{Int}}()
  counts = Dict{Int,Int}()
  for event in events
    i = event.individual
    haskey(law.coverage, i) && !isempty(law.coverage[i]) || continue
    if event.transition in suppressed && haskey(pending, i)
      for k in pending[i]
        onset, _, order = onsets[k]
        onsets[k] = (onset, event.time, order)
      end
      empty!(pending[i])
    end
    if event.transition in reported && (law.recurrent || !haskey(counts, i))
      counts[i] = get(counts, i, 0) + 1
      push!(onsets, (event, Inf, counts[i]))
      isempty(law.suppress_on) || push!(get!(Vector{Int}, pending, i), length(onsets))
    end
  end
  return onsets
end

_observation_value(value::UnivariateDistribution, args...) = value

function _report_distribution(h::History, law::DelayedReports, onset, parameters)
  delay = _observation_value(law.delay, h, onset, parameters)
  supported = delay isa ContinuousUnivariateDistribution ||
              (delay isa DiscreteUnivariateDistribution && eltype(delay) <: Integer)
  supported && minimum(delay) >= 0 ||
    throw(ArgumentError("Use a continuous or integer delay with nonnegative support"))
  return delay
end

_report_logdifference(a, b) = b < a ? a + log(-expm1(b - a)) : -Inf

# Distinct ends of a very short interval can have identical log CDFs.
# For a uniform law the overlap itself gives the exact numerator.
# Suppression at time t excludes a report at t. Integer delays put mass
# on that boundary, so count days in [lo, hi) explicitly. In an extreme
# tail a CDF difference can round to zero even on the log scale.
function _report_interval_logmass(delay::DiscreteUnivariateDistribution, lo, hi)
  lo < hi || return -Inf
  first_day = ceil(Int, lo)
  hi == Inf && return first_day == 0 ? 0.0 : logccdf(delay, first_day - 1)
  last_day = ceil(Int, hi) - 1
  last_day < first_day && return -Inf
  # For short windows it is cheaper and more accurate to add masses
  # directly. Some distributions also fail to evaluate the log CDF
  # deep in the left tail even when every log mass is representable.
  if last_day - first_day > 32
    upper = cdf(delay, last_day)
    if upper > 0.5
      left_tail = first_day == 0 ? 0.0 : logccdf(delay, first_day - 1)
      right_tail = logccdf(delay, last_day)
      left_tail > right_tail && return _report_logdifference(left_tail, right_tail)
    elseif upper >= floatmin(Float64)
      lower = first_day == 0 ? 0.0 : cdf(delay, first_day - 1)
      upper > lower && return log(upper - lower)
    end
  end
  total = -Inf
  for day in first_day:last_day
    total = _report_logadd(total, logpdf(delay, day))
  end
  return total
end

function _report_interval_logmass(delay::Uniform, lo, hi)
  a, b = minimum(delay), maximum(delay)
  span = min(hi,b) - max(lo,a)
  return span > 0 ? log(span) - log(b-a) : -Inf
end

function _report_interval_logmass(delay, lo, hi)
  hi > lo || return -Inf
  upper_logcdf = logcdf(delay, hi)
  if upper_logcdf < log(0.5)
    return _report_logdifference(upper_logcdf, logcdf(delay, lo))
  end
  return _report_logdifference(logccdf(delay, lo), logccdf(delay, hi))
end

function _report_logadd(a, b)
  lower, upper = minmax(a, b)
  # Distinct report assignments can both have infinite density at
  # zero delay. Their sum is infinite without evaluating Inf - Inf.
  return lower == -Inf || upper == Inf ? upper : upper + log1p(exp(lower - upper))
end

function _report_time_supported(time, onset, stop, windows)
  return onset <= time < stop && any(a <= time <= b for (a, b) in windows)
end

# A delay of four days from 0.1 is recorded as 4.1, although subtracting
# those two dates in floating point can yield 3.9999999999999996. Recover
# an integer only if adding it to the onset gives the exact recorded date.
_delay_coordinate(delay, onset, date) = date - onset
function _delay_coordinate(delay::DiscreteUnivariateDistribution, onset, date)
  difference = date - onset
  days = round(difference)
  return onset + days == date ? days : difference
end

function _unobserved_delay_logmass(delay, windows, onset, stop, domain_end)
  logmass = -Inf
  cursor = 0.0
  for (a, b) in windows
    lower = max(0.0, _delay_coordinate(delay, onset, a))
    # Surveillance includes its last day, but suppression excludes its own.
    right = delay isa DiscreteUnivariateDistribution ? floor(_delay_coordinate(delay, onset, b)) + 1 : b - onset
    upper = min(_delay_coordinate(delay, onset, stop), right)
    lower < upper || continue
    logmass = _report_logadd(logmass, _report_interval_logmass(delay, cursor, lower))
    cursor = max(cursor, upper)
  end
  return _report_logadd(logmass, _report_interval_logmass(delay, cursor, domain_end))
end

# Raw occurrence IDs are editing handles. A likelihood depending on those
# handles would introduce an extra random variable with no proposal law.
# Give callbacks the same deterministic IDs for every copy of a physical path.
function _observation_history(h)
  path = copy(h)
  n = individuals(h)
  counts = zeros(Int, n)
  for (k, e) in enumerate(h)
    i = e.individual
    path.events[k] = Event(i + n * counts[i], i, e.transition, e.time)
    counts[i] += 1
  end
  return path
end

function _report_history(h, law)
  law.detection isa Real && law.delay isa UnivariateDistribution && return h
  return _observation_history(h)
end

function _forced_report_time(rng, delay::DiscreteUnivariateDistribution, onset, stop, logmass)
  target = logmass - randexp(rng)
  cumulative = -Inf
  for day in 0:(ceil(Int, _delay_coordinate(delay, onset, stop)) - 1)
    cumulative = _report_logadd(cumulative, logpdf(delay, day))
    cumulative >= target && return onset + day
  end
  throw(ArgumentError("The reporting interval contains no supported delay"))
end

# For a nonnegative continuous delay, F(x) / F(limit) is the forced CDF.
# Invert on the log scale so the draw works even when F(limit) rounds to 0.
function _forced_report_time(rng, delay, onset, stop, logmass)
  target = logmass - randexp(rng)
  lo, hi = 0.0, stop - onset
  while true
    mid = lo + (hi - lo) / 2
    lo < mid < hi || break
    if logcdf(delay, mid) < target
      lo = mid
    else
      hi = mid
    end
  end
  time = onset + hi
  onset < time < stop && isfinite(logpdf(delay, time - onset)) ||
    throw(ArgumentError("Cannot represent a supported report time before suppression"))
  return time
end

function observe(rng::AbstractRNG, h::History, law::DelayedReports, parameters=NamedTuple())
  h = _report_history(h, law)
  reports = Report[]
  for (onset, stop, order) in _report_onsets(h, law)
    detection = _observation_probability(_observation_value(law.detection, h, onset, parameters))
    detection == 0 && continue
    delay = _report_distribution(h, law, onset, parameters)
    forced = law.force && isfinite(stop)
    logmass = forced ? _report_interval_logmass(delay, 0.0, _delay_coordinate(delay, onset.time, stop)) : 0.0
    isfinite(logmass) || throw(ArgumentError("forced report has no delay mass before suppression"))
    _observation_draw(rng, detection) || continue
    time = forced ? _forced_report_time(rng, delay, onset.time, stop, logmass) :
                    onset.time + rand(rng, delay)
    if _report_time_supported(time, onset.time, stop, law.coverage[onset.individual])
      isfinite(logpdf(delay, _delay_coordinate(delay, onset.time, time))) ||
        throw(ArgumentError("The delay cannot be represented at this time scale. Recenter the dates."))
      push!(reports, Report(onset.individual, time, law.recurrent ? order : 0))
    end
  end
  sort!(reports; by=report -> (report.time, report.individual))
  return reports
end

# Contribution for one eligible onset. Integrate silence directly so that
# small unobserved tails survive even when the detection CDF rounds to one.
function _report_term(h, law, onset, stop, time, p)
  u = onset.time
  windows = law.coverage[onset.individual]
  detection = _observation_probability(_observation_value(law.detection, h, onset, p))
  iszero(detection) && return time === nothing ? 0.0 : -Inf
  delay = _report_distribution(h, law, onset, p)
  domain_end = law.force ? _delay_coordinate(delay, u, stop) : Inf
  normalizer = _report_interval_logmass(delay, 0.0, domain_end)
  normalizer == -Inf && return -Inf
  if time === nothing
    mass = _unobserved_delay_logmass(delay, windows, u, stop, domain_end)
    return min(0.0, _report_logadd(log1p(-detection), log(detection) + mass - normalizer))
  end
  _report_time_supported(time, u, stop, windows) || return -Inf
  return log(detection) + logpdf(delay, _delay_coordinate(delay, u, time)) - normalizer
end

function _report_score(h, law, onsets, reports, p, score)
  length(reports) <= length(onsets) || return -Inf
  # First-onset reporting has no assignment problem. There is at most
  # one onset per person, and an optional report can only belong to it.
  if !law.recurrent
    isempty(onsets) && return score
    onset, stop, _ = only(onsets)
    report = isempty(reports) ? nothing : only(reports)
    report !== nothing && report.occurrence > 1 && return -Inf
    time = report === nothing ? nothing : report.time
    return score + _report_term(h, law, onset, stop, time, p)
  end
  labelled = Dict{Int,Float64}()
  unknown = Float64[]
  for r in reports
    if r.occurrence == 0
      push!(unknown, r.time)
    else
      k = r.occurrence
      k <= length(onsets) && !haskey(labelled, k) || return -Inf
      labelled[k] = r.time
    end
  end
  # The keys record which anonymous report dates have already been used.
  # Each path through the recursion is a different matching. Emission times
  # are dated, so there is no extra factorial for observing the sorted list.
  mass = isempty(unknown) ? nothing : Dict(BitSet() => zero(score))
  remaining = length(onsets) - length(labelled)
  for (onset, stop, k) in onsets
    term = _report_term(h, law, onset, stop, get(labelled, k, nothing), p)
    if haskey(labelled, k) || mass === nothing
      term == -Inf && return -Inf
      score += term
    else
      # Later onsets cannot explain earlier reports. A report at the
      # next onset is still possible there, because delays may be zero.
      deadline = k < length(onsets) ? first(onsets[k+1]).time : Inf
      due = BitSet(j for j in eachindex(unknown) if unknown[j] < deadline)
      remaining -= 1
      matched = [(j, _report_term(h, law, onset, stop, t, p))
                 for (j, t) in enumerate(unknown) if onset.time <= t < stop]
      next = empty(mass)
      for (used, weight) in mass
        # Silence also needs enough later, unlabelled onsets for all
        # reports that remain to be assigned.
        if term > -Inf && length(unknown) - length(used) <= remaining && issubset(due, used)
          next[used] = _report_logadd(get(next, used, -Inf), weight + term)
        end
        for (j, logprob) in matched
          (j in used || logprob == -Inf) && continue
          assigned = push!(copy(used), j)
          issubset(due, assigned) || continue
          next[assigned] = _report_logadd(get(next, assigned, -Inf), weight + logprob)
        end
      end
      isempty(next) && return -Inf
      mass = next
    end
  end
  mass === nothing && return score
  matches = get(mass, BitSet(eachindex(unknown)), -Inf)
  return matches == -Inf ? -Inf : score + matches
end

function observation_loglikelihood(h::History, law::DelayedReports, data::AbstractVector,
                                   parameters=NamedTuple())
  return _report_loglikelihood(h, law, data, parameters, 0.0)
end

function _report_loglikelihood(h, law, data, parameters, score)
  h = _report_history(h, law)
  group = Dict{Int,Vector{Tuple{Event,Float64,Int}}}()
  for row in _report_onsets(h, law)
    push!(get!(valtype(group), group, first(row).individual), row)
  end
  reports = Dict{Int,Vector{Report}}()
  for r in data
    r isa Report && haskey(group, r.individual) || return -Inf
    push!(get!(Vector{Report}, reports, r.individual), r)
  end
  for (i, onsets) in group
    term = _report_score(h, law, onsets, get(reports, i, ()), parameters, zero(score))
    term == -Inf && return -Inf
    score += term
  end
  return score
end

"""
    CallbackObservation(simulate, score; support=nothing)

An observation law defined by `simulate(rng, history, parameters)` and
`score(history, data, parameters)`, returning generated data and a normalized
conditional log likelihood, respectively. An optional `support(history, data,
parameters)` predicate defines hard constraints. Unsupported data score `-Inf`.
Callbacks receive the epidemic history without transmission sources.
The `k`th jump of person `i` has canonical ID `i + (k-1)*n` in every
callback, where `n` is the roster size. Original occurrence IDs remain
on stored histories and episode links and carry no statistical information.
"""
struct CallbackObservation{G,L,S}
  simulate::G
  score::L
  support::S
end

CallbackObservation(simulate, score; support=nothing) = CallbackObservation(simulate, score, support)

_observation_supported(law::CallbackObservation, h, data, p) =
  law.support === nothing || law.support(h, data, p)

function observe(rng::AbstractRNG, h::History, law::CallbackObservation, parameters=NamedTuple())
  h = _observation_history(h)
  data = law.simulate(rng, h, parameters)
  _observation_supported(law, h, data, parameters) ||
    throw(ArgumentError("generated observation falls outside the law's support"))
  return data
end

function observation_loglikelihood(h::History, law::CallbackObservation, data, parameters=NamedTuple())
  h = _observation_history(h)
  return _observation_supported(law, h, data, parameters) ? law.score(h, data, parameters) : -Inf
end

"""
    IndependentObservations(first, second, ...)

Combine surveillance channels that are conditionally independent given the
history and parameters. Supply each measurement exactly once in a tuple
matching this order. For dependent channels use a joint `CallbackObservation`.
"""
struct IndependentObservations{T<:Tuple}
  laws::T
  function IndependentObservations(first, second, rest...)
    laws = (first, second, rest...)
    any(x -> x isa IndependentObservations || x === nothing, laws) &&
      throw(ArgumentError("Supply individual observation laws"))
    return new{typeof(laws)}(laws)
  end
end

_observations(::Nothing, data) = ()
_observations(law, data) = ((law, data),)
function _observations(law::IndependentObservations, data)
  data isa Tuple && length(law.laws) == length(data) ||
    throw(DimensionMismatch("Supply one data set per observation law"))
  return zip(law.laws, data)
end

function observe(rng::AbstractRNG, h::History, law::IndependentObservations, p=NamedTuple())
  return map(l -> observe(rng, h, l, p), law.laws)
end

function observation_loglikelihood(h::History, law::IndependentObservations, data, p=NamedTuple())
  score = 0.0
  for (component, recorded) in _observations(law, data)
    term = observation_loglikelihood(h, component, recorded, p)
    term == -Inf && return -Inf
    score += term
  end
  return score
end

# A parameter update can reuse an observation term only when the path
# is unchanged and no callback can read the changed parameters.
_fixed_evidence(law) = false
_fixed_evidence(::Nothing) = true
_fixed_evidence(law::VisitSchedule) =
  law.sensitivity isa Real && law.specificity isa Real && law.missed isa Union{Real,AbstractVector{Bool}}
_fixed_evidence(law::DelayedReports) =
  law.detection isa Real && law.delay isa ContinuousUnivariateDistribution
_fixed_evidence(law::IndependentObservations) = all(_fixed_evidence,law.laws)
