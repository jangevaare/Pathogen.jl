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
  positive_state = state_at(h, individual, time; side=:right) in law.positive_states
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
  for ((k, (i, t)), result) in zip(enumerate(law.visits), data)
    missed = _missed_probability(law, k, i, t, parameters)
    if ismissing(result)
      missed == 0 && return -Inf
      score += log(missed)
    elseif result isa Bool
      missed == 1 && return -Inf
      positive_state, accuracy = _test_accuracy(h, law, i, t, parameters)
      score += log1p(-missed) + (result == positive_state ? log(accuracy) : log1p(-accuracy))
    else
      return -Inf
    end
  end
  return score
end

"""
    Report(individual, time)

An observed report containing a roster index and a report time. The onset
transition and its time are latent.
"""
struct Report
  individual::Int
  time::Float64
end

"""
    DelayedReports(transitions, coverage; delay, detection=1.0,
                   suppress_on=Symbol[], force=false)

Surveil the first occurrence of any selected transition per individual.
Each such onset can yield at most one report, independent across people
given the history. Later onsets and initial states do not generate reports.
`coverage` maps individual indices to collections of `(start, stop)` intervals
inside process follow-up. Missing keys or empty collections mean no coverage.
Overlapping intervals are treated as a union.

`delay` is a continuous, nonnegative delay distribution, and `detection` is a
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
  transitions::Set{Symbol}
  coverage::Dict{Int,Vector{Tuple{Float64,Float64}}}
  delay::D
  detection::P
  suppress_on::Set{Symbol}
  force::Bool
end

function DelayedReports(transitions, coverage; delay, detection=1.0,
                        suppress_on=Symbol[], force::Bool=false)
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
  return DelayedReports(Set{Symbol}(transitions), windows, delay, detection,
                        Set{Symbol}(suppress_on), force)
end

function _report_onsets(h::History, law::DelayedReports)
  all(name -> haskey(h.graph.index, name), law.transitions) &&
    all(name -> haskey(h.graph.index, name), law.suppress_on) ||
    throw(ArgumentError("a reporting transition is missing from the disease graph"))
  for (i, intervals) in law.coverage
    i <= length(h.initial) || throw(ArgumentError("coverage lies outside the history roster"))
    for (a, b) in intervals
      h.window[1] <= a && b <= h.window[2] ||
        throw(ArgumentError("coverage lies outside process follow-up"))
    end
  end
  onsets = Tuple{Occurrence,Float64}[]
  positions = Dict{Int,Int}()
  for event in h.events
    i = event.individual
    haskey(law.coverage, i) && !isempty(law.coverage[i]) || continue
    position = get(positions, i, 0)
    if position == 0
      event.transition in law.transitions || continue
      push!(onsets, (event, Inf))
      positions[i] = length(onsets)
    elseif event.transition in law.suppress_on
      onset, stop = onsets[position]
      isinf(stop) && (onsets[position] = (onset, event.time))
    end
  end
  return onsets
end

_observation_value(value::UnivariateDistribution, args...) = value

function _report_distribution(h::History, law::DelayedReports, onset, parameters)
  delay = _observation_value(law.delay, h, onset, parameters)
  delay isa ContinuousUnivariateDistribution && minimum(delay) >= 0 ||
    throw(ArgumentError("report delay must be a continuous distribution with nonnegative support"))
  return delay
end

_report_logdifference(a, b) = b < a ? a + log(-expm1(b - a)) : -Inf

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
  return isinf(lower) && lower < 0 ? upper : upper + log1p(exp(lower - upper))
end

function _report_time_supported(time, onset, stop, windows)
  return onset <= time < stop && any(a <= time <= b for (a, b) in windows)
end

function _unobserved_delay_logmass(delay, windows, onset, stop, domain_end)
  logmass = -Inf
  cursor = 0.0
  for (a, b) in windows
    lower = max(0.0, a - onset)
    upper = min(stop, b) - onset
    lower < upper || continue
    logmass = _report_logadd(logmass, _report_interval_logmass(delay, cursor, lower))
    cursor = upper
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
    path.events[k] = Occurrence(i + n * counts[i], i, e.transition, e.time)
    counts[i] += 1
  end
  return path
end

function _report_history(h, law)
  law.detection isa Real && law.delay isa UnivariateDistribution && return h
  return _observation_history(h)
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
  for (onset, stop) in _report_onsets(h, law)
    detection = _observation_probability(_observation_value(law.detection, h, onset, parameters))
    detection == 0 && continue
    delay = _report_distribution(h, law, onset, parameters)
    forced = law.force && isfinite(stop)
    logmass = forced ? _report_interval_logmass(delay, 0.0, stop - onset.time) : 0.0
    isfinite(logmass) || throw(ArgumentError("forced report has no delay mass before suppression"))
    _observation_draw(rng, detection) || continue
    time = forced ? _forced_report_time(rng, delay, onset.time, stop, logmass) :
                    onset.time + rand(rng, delay)
    if _report_time_supported(time, onset.time, stop, law.coverage[onset.individual])
      push!(reports, Report(onset.individual, time))
    end
  end
  sort!(reports; by=report -> (report.time, report.individual))
  return reports
end

function observation_loglikelihood(h::History, law::DelayedReports, data::AbstractVector,
                                   parameters=NamedTuple())
  h = _report_history(h, law)
  onsets = _report_onsets(h, law)
  reports = Dict{Int,Float64}()
  for report in data
    report isa Report && !haskey(reports, report.individual) || return -Inf
    reports[report.individual] = report.time
  end
  score = 0.0
  for (onset, stop) in onsets
    i, u = onset.individual, onset.time
    windows = law.coverage[i]
    time = pop!(reports, i, nothing)
    detection = _observation_probability(_observation_value(law.detection, h, onset, parameters))
    if detection == 0
      time === nothing || return -Inf
      continue
    end
    delay = _report_distribution(h, law, onset, parameters)
    domain_end = law.force ? stop - u : Inf
    normalizer = _report_interval_logmass(delay, 0.0, domain_end)
    normalizer == -Inf && return -Inf
    if time === nothing
      # Integrate the unobserved part directly so a small tail stays in the likelihood.
      logmass = _unobserved_delay_logmass(delay, windows, u, stop, domain_end)
      contribution = min(0.0, _report_logadd(log1p(-detection), log(detection) + logmass - normalizer))
    else
      _report_time_supported(time, u, stop, windows) || return -Inf
      contribution = log(detection) + logpdf(delay, time - u) - normalizer
    end
    contribution == -Inf && return -Inf
    score += contribution
  end
  return isempty(reports) ? score : -Inf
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
