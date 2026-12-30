"""
    InferenceQuestion

A question about one outbreak or its parameters. Choose a specific question such
as [`InfectionDate`](@ref) or define a [`CustomQuestion`](@ref). Person indices
refer to population rows. Count episodes from the start of follow-up, excluding
infection already present at entry.

Where supported, `estimator=:conditional` averages over an unknown part of a
history. Use `:draw` for the realized answer in each saved state. The default
`:auto` lets the plan choose. See [`posterior`](@ref) for the answer and its
conditioning event.
"""
abstract type InferenceQuestion end

function _requested_method(method)
  method in (:auto, :draw, :conditional) ||
    throw(ArgumentError("Choose :auto, :draw or :conditional for the estimator"))
  return method
end

function _question_time(time)
  isnothing(time) && return nothing
  time isa Real && isfinite(time) || throw(ArgumentError("Supply a finite time"))
  # A rounded query can cross a jump. Preserve extra precision near event times.
  return time == Float64(time) ? Float64(time) : convert(BigFloat,time)
end

function _positive_index(index::Integer)
  index > 0 || throw(ArgumentError("Use positive person and episode numbers"))
  return Int(index)
end

"""Whether person `i` acquired at least once during follow-up, through `time`."""
struct EverInfected{T} <: InferenceQuestion
  person::Int
  time::T
  estimator::Symbol
  function EverInfected(i::Integer; time=nothing, estimator=:auto)
    when = _question_time(time)
    return new{typeof(when)}(_positive_index(i), when, _requested_method(estimator))
  end
end

"""Whether person `i` was infectious at `time`, after any events at that time."""
struct InfectiousAt{T} <: InferenceQuestion
  person::Int
  time::T
  estimator::Symbol
  function InfectiousAt(i::Integer, time; estimator=:auto)
    when = _question_time(time)
    return new{typeof(when)}(_positive_index(i), when, _requested_method(estimator))
  end
end
InfectiousAt(i::Integer; time=nothing, estimator=:auto) = InfectiousAt(i,time; estimator)

"""Number of acquisitions by `i` during follow-up through `time`, including repeats."""
struct EpisodeCount{T} <: InferenceQuestion
  person::Int
  time::T
  function EpisodeCount(i::Integer; time=nothing)
    when = _question_time(time)
    return new{typeof(when)}(_positive_index(i), when)
  end
end

"""Acquisition time of the specified follow-up episode of `i`, given it occurred."""
struct InfectionDate <: InferenceQuestion
  person::Int
  episode::Int
  function InfectionDate(i::Integer; episode::Integer=1, estimator=:draw)
    _requested_method(estimator) === :conditional &&
      throw(ArgumentError("Use saved dates for an infection date question"))
    return new(_positive_index(i), _positive_index(episode))
  end
end

"""Whether `i` acquired strictly before `j`, given both episodes. A tie counts as false."""
struct Before <: InferenceQuestion
  person::Int
  other::Int
  episode::Int
  other_episode::Int
  function Before(i::Integer, j::Integer; episode::Integer=1, other_episode::Integer=1)
    i != j || throw(ArgumentError("Choose two different people"))
    return new(_positive_index(i), _positive_index(j), _positive_index(episode),
               _positive_index(other_episode))
  end
end

"""
    InfectedBy(recipient, source; episode=1, estimator=:auto)

Whether `source` (any episode) infected `recipient`, given the recipient's
specified follow-up episode. Use source `0` for acquisition from outside.
"""
struct InfectedBy <: InferenceQuestion
  person::Int
  other::Int
  episode::Int
  estimator::Symbol
  function InfectedBy(recipient::Integer, source::Integer; episode::Integer=1, estimator=:auto)
    source >= 0 && source != recipient ||
      throw(ArgumentError("Supply another person or use zero for acquisition from outside"))
    return new(_positive_index(recipient), Int(source), _positive_index(episode),
               _requested_method(estimator))
  end
end

"""Number of follow-up acquisitions attributed to outside pressure. Excludes entry episodes."""
struct IntroductionCount <: InferenceQuestion
  estimator::Symbol
  IntroductionCount(; estimator=:auto) = new(_requested_method(estimator))
end

_route_episode(i::Integer) = _route_episode((i,1))
function _route_episode(pair)
  pair isa Tuple{Integer,Integer} && pair[1] > 0 && pair[2] >= 0 ||
    throw(ArgumentError("Use a person number or a (person, episode) pair with episode ≥ 0"))
  return (Int(pair[1]), Int(pair[2]))
end

"""
    TransmissionRoute(source, recipient, rest...; introduced=false, estimator=:auto)

Whether all consecutive links occurred in one history, given that all
specified episodes exist. Each argument is a person (first follow-up
episode) or a tuple `(person, episode)`. Only the first episode can be
active at entry, written `(person, 0)`. Set `introduced=true` to require
an outside source for the first episode as well. Event order determines
source eligibility at ties.
"""
struct TransmissionRoute{N} <: InferenceQuestion
  route::NTuple{N,Tuple{Int,Int}}
  introduced::Bool
  estimator::Symbol
  function TransmissionRoute(source, recipient, rest...; introduced::Bool=false, estimator=:auto)
    route = map(_route_episode, (source,recipient,rest...))
    allunique(route) && all(i -> route[i][1] != route[i-1][1] && route[i][2] > 0,2:length(route)) ||
      throw(ArgumentError("Use distinct episodes, changing person for every link"))
    introduced && iszero(first(route)[2]) &&
      throw(ArgumentError("An entry episode has no incoming link"))
    return new{length(route)}(route, introduced, _requested_method(estimator))
  end
end

"""
    ReproductionNumber(; from=nothing, to=nothing, cutoff=nothing, estimator=:auto)

Realized direct child acquisitions through `cutoff` per episode acquired
in `(from, to]`, averaging equally over episodes in each nonempty cohort.
Omitting `from` includes all follow-up acquisitions. `to` defaults to
`cutoff`, which defaults to the end of follow-up. Entry episodes are
excluded from the cohort. Episodes still active at the cutoff can have
later children. A draw with an empty cohort is undefined.
For a renewal-model reproduction number, see [`estimate_Rt`](@ref).
"""
struct ReproductionNumber{F,T,C} <: InferenceQuestion
  from::F
  to::T
  cutoff::C
  estimator::Symbol
  function ReproductionNumber(; from=nothing, to=nothing, cutoff=nothing, estimator=:auto)
    lower, upper, horizon = map(_question_time, (from,to,cutoff))
    stop = isnothing(upper) ? horizon : upper
    (isnothing(lower) || isnothing(stop) || lower < stop) &&
      (isnothing(upper) || isnothing(horizon) || upper <= horizon) ||
      throw(ArgumentError("End the increasing cohort interval on or before the cutoff"))
    return new{typeof(lower),typeof(upper),typeof(horizon)}(
      lower, upper, horizon, _requested_method(estimator))
  end
end

"""Value of an estimated parameter by name. Supply `units` to annotate the result."""
struct ParameterValue <: InferenceQuestion
  parameter::Symbol
  units::String
  ParameterValue(name::Symbol; units="") = new(name,String(units))
end

"""Value of a named molecular clock rate in substitutions per site per time unit."""
ClockRate(name::Symbol=:clock; units="substitutions per site per time unit") =
  ParameterValue(name; units)

"""
    CustomQuestion(label, f; outcome=:continuous, units="", always_defined=false, conditioning=...)

Call `f(draw)` once per evaluated state. Return a finite real answer or
`missing` when the question is undefined. Choose `:binary` for zero or one,
`:count` for nonnegative integers, `:discrete` for other discrete values,
or `:continuous` for a measured quantity. Describe what must hold for an
answer to exist in `conditioning`. The function must be deterministic,
treat the draw as read-only and be available to any recording workers.

Set `always_defined=true` if every supported history has a numeric answer,
including a count that can be zero. The pilot can then compare schedules
without estimating the probability that the answer exists. Returning
`missing` violates this declaration and raises an error. The description
in `conditioning` alone never makes this guarantee.
"""
struct CustomQuestion{F} <: InferenceQuestion
  label::String
  f::F
  outcome::Symbol
  units::String
  conditioning::String
  always_defined::Bool
  function CustomQuestion(label::AbstractString, f::F; outcome=:continuous, units="",
                          always_defined::Bool=false,
                          conditioning=always_defined ? "all histories" : "the answer is defined") where F
    isempty(strip(label)) && throw(ArgumentError("Supply a label for the question"))
    outcome in (:binary,:count,:discrete,:continuous) ||
      throw(ArgumentError("Use :binary, :count, :discrete or :continuous for the outcome"))
    return new{F}(label, f, outcome, units, conditioning, always_defined)
  end
end

const _StatusQuestion = Union{EverInfected,InfectiousAt}
const _TimedQuestion = Union{_StatusQuestion,EpisodeCount}
const _SourceCount = Union{IntroductionCount,ReproductionNumber}
const _MultipleSources = Union{_SourceCount,TransmissionRoute}
const _SourceQuestion = Union{InfectedBy,_MultipleSources}
_multi_source_question(q) = q isa _MultipleSources
_requested_estimator(q::InferenceQuestion) = :draw
_requested_estimator(q::Union{_StatusQuestion,_SourceQuestion}) = q.estimator

_question_outcome(q::Union{_StatusQuestion,Before,InfectedBy,TransmissionRoute}) = :binary
_question_outcome(q::Union{IntroductionCount,EpisodeCount}) = :count
_question_outcome(q::Union{InfectionDate,ReproductionNumber,ParameterValue}) = :continuous
_question_outcome(q::CustomQuestion) = q.outcome
_question_units(q::InferenceQuestion) = ""
_question_units(q::InfectionDate) = "time units"
_question_units(q::EpisodeCount) = "episodes"
_question_units(q::IntroductionCount) = "introductions"
_question_units(q::ReproductionNumber) = "child acquisitions per episode"
_question_units(q::Union{ParameterValue,CustomQuestion}) = q.units

_person_label(i, labels) = isnothing(labels) ? "person $i" : labels[i]
_episode_label(i, n, labels) = _person_label(i,labels) * (n == 0 ? " at entry" : ", episode $n")
_query_date(q) = isnothing(q.time) ? "the end of follow-up" : string(q.time)
_question_label(q::ParameterValue, labels=nothing) = string(q.parameter)
_question_label(q::CustomQuestion, labels=nothing) = q.label
_question_label(q::IntroductionCount, labels=nothing) = "Introductions from outside during follow-up"
_question_label(q::EverInfected, labels=nothing) =
  "Did $(_person_label(q.person,labels)) acquire infection by $(_query_date(q))?"
_question_label(q::InfectiousAt, labels=nothing) =
  "Was $(_person_label(q.person,labels)) infectious at $(_query_date(q))?"
_question_label(q::EpisodeCount, labels=nothing) =
  "Acquisitions by $(_query_date(q)) for $(_person_label(q.person,labels))"
_question_label(q::InfectionDate, labels=nothing) =
  "Acquisition time for $(_episode_label(q.person,q.episode,labels))"
function _question_label(q::Before, labels=nothing)
  first = _episode_label(q.person,q.episode,labels)
  second = _episode_label(q.other,q.other_episode,labels)
  return "Did $first begin before $second?"
end
function _question_label(q::InfectedBy, labels=nothing)
  recipient = _person_label(q.person, labels)
  q.other == 0 && return "Did $recipient acquire episode $(q.episode) from outside?"
  return "Did $(_person_label(q.other,labels)) infect $recipient in episode $(q.episode)?"
end
function _question_label(q::TransmissionRoute, labels=nothing)
  episodes = join((_episode_label(i,n,labels) for (i,n) in q.route), " → ")
  return q.introduced ? "Outside → " * episodes : episodes
end
function _question_label(q::ReproductionNumber, labels=nothing)
  start = something(q.from, "start")
  stop = something(q.to, q.cutoff, "end")
  return "Child acquisitions per episode in ($start, $stop] through $(something(q.cutoff,"end"))"
end

_conditioning(q::InferenceQuestion, labels) = "all histories"
_conditioning(q::Union{InfectedBy,InfectionDate}, labels) =
  "episode $(q.episode) occurred for $(_person_label(q.person,labels))"
_conditioning(q::Before, labels) = "both selected episodes occurred"
_conditioning(q::TransmissionRoute, labels) = "all selected episodes occurred"
_conditioning(q::ReproductionNumber, labels) = "the cohort contains at least one episode"
_conditioning(q::CustomQuestion, labels) = q.conditioning
