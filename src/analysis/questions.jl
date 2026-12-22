"""
    InferenceQuestion(:ever, i; time=nothing, estimator=:auto)
    InferenceQuestion(:infectious, i; time=nothing, estimator=:auto)
    InferenceQuestion(:episodes, i; time=nothing)
    InferenceQuestion(:date, i; episode=1)
    InferenceQuestion(:order, i, j; episode=1, other_episode=1)
    InferenceQuestion(:source, i, j; episode=1, estimator=:auto)
    InferenceQuestion(:parameter, :beta)
    InferenceQuestion(label, f)

A quantity to estimate from a fit. Person indices refer to the roster.
Count acquisitions during follow-up, excluding infections already present
at entry. The default time is the end of follow-up. `:date` conditions on
the requested episode occurring. `:order` asks whether i acquired before j,
given that both episodes occurred. `:source` asks whether person j (any
episode) infected i, given the specified acquisition of i. Use j=0 for
external pressure. A source question needs decomposed rates.

Choose `estimator=:draw` for a sampled value or `:conditional` for averaging
over a supported person path or parent. The default `:auto` uses a
conditional calculation when available. See [`sampling_plan`](@ref).

For a custom question, provide a string label and a callable `f(draw)`
that returns a finite real number or `missing` when the question is
undefined. The callable must treat the draw as read-only and be usable on
the worker when recording there. Keep its calculation deterministic.
"""
struct InferenceQuestion{T}
  kind::Symbol
  person::Int
  other::Int
  time::Union{Nothing,Float64,BigFloat}
  episode::Int
  other_episode::Int
  parameter::Union{Nothing,Symbol}
  estimator::Symbol
  detail::T
  function InferenceQuestion(kind::Symbol, i::Integer, j::Integer=-1;
                             time=nothing, episode::Integer=1, other_episode::Integer=1,
                             estimator::Symbol=:auto)
    kind in (:ever,:infectious,:episodes,:date,:order,:source) ||
      throw(ArgumentError("Choose a status, date, order, episode count or source"))
    estimator in (:auto,:conditional,:draw) || throw(ArgumentError("Unknown estimator"))
    i > 0 && episode > 0 && other_episode > 0 ||
      throw(ArgumentError("Use positive person and episode indices"))
    if kind === :order || kind === :source
      j != i && (j > 0 || kind === :source && j == 0) ||
        throw(ArgumentError("Supply another person or use zero for an external source"))
    elseif j != -1
      throw(ArgumentError("Only order and source questions use a second person"))
    end
    time === nothing || (kind in (:ever,:infectious,:episodes) && isfinite(time)) ||
      throw(ArgumentError("Supply a finite time only for status or count questions"))
    episode == 1 || kind in (:date,:order,:source) ||
      throw(ArgumentError("Status and count questions refer to all episodes through the query time"))
    other_episode == 1 || kind === :order || throw(ArgumentError("Use other_episode only for order"))
    when = time === nothing ? nothing : time == Float64(time) ? Float64(time) : convert(BigFloat,time)
    return new{Nothing}(kind,i,j,when,episode,other_episode,nothing,estimator,nothing)
  end
  function InferenceQuestion(kind::Symbol, name::Symbol)
    kind === :parameter || throw(ArgumentError("Specify :parameter and a prior name"))
    return new{Nothing}(kind,0,0,nothing,1,1,name,:draw,nothing)
  end
  function InferenceQuestion(label::AbstractString, f::F) where F
    isempty(label) && throw(ArgumentError("Supply a label for the question"))
    detail = (label=String(label), f=f)
    return new{typeof(detail)}(:callback,0,0,nothing,1,1,nothing,:draw,detail)
  end
  function InferenceQuestion(::Val{kind}, detail::Tuple, estimator::Symbol) where kind
    estimator in (:auto,:conditional,:draw) || throw(ArgumentError("Unknown estimator"))
    return new{typeof(detail)}(kind,0,0,nothing,1,1,nothing,estimator,detail)
  end
end

"""Whether person `i` acquired at least once during follow-up, through `time`."""
EverInfected(i::Integer; time=nothing, estimator::Symbol=:auto) =
  InferenceQuestion(:ever,i;time=time,estimator=estimator)

"""Whether person `i` was infectious at `time`, after events at that time."""
InfectiousAt(i::Integer,time;estimator::Symbol=:auto) =
  InferenceQuestion(:infectious,i;time=time,estimator=estimator)

"""Number of follow-up acquisitions by `i` through `time`, including repeats."""
EpisodeCount(i::Integer;time=nothing) = InferenceQuestion(:episodes,i;time=time)

"""Acquisition date of the `episode`th follow-up episode of `i`, if it exists."""
InfectionDate(i::Integer;episode::Integer=1) = InferenceQuestion(:date,i;episode=episode)

"""Whether `i` acquired strictly before `j`, given that both specified episodes exist."""
Before(i::Integer,j::Integer;episode::Integer=1,other_episode::Integer=1) =
  InferenceQuestion(:order,i,j;episode=episode,other_episode=other_episode)

"""
    InfectedBy(recipient, source; episode=1, estimator=:auto)

Whether `source` (any episode) infected `recipient`, given the recipient's
specified follow-up episode. Use source `0` for acquisition from outside.
"""
InfectedBy(recipient::Integer,source::Integer;episode::Integer=1,estimator::Symbol=:auto) =
  InferenceQuestion(:source,recipient,source;episode=episode,estimator=estimator)

"""Number of follow-up acquisitions attributed to outside pressure. Excludes entry episodes."""
IntroductionCount(;estimator::Symbol=:auto) = InferenceQuestion(Val(:introductions),(),estimator)

_route_episode(i::Integer) = _route_episode((i,1))
function _route_episode(pair)
  pair isa Tuple{Integer,Integer} && pair[1] > 0 && pair[2] >= 0 ||
    throw(ArgumentError("Use a positive person index or a (person, episode) pair with episode ≥ 0"))
  return (Int(pair[1]),Int(pair[2]))
end

"""
    TransmissionRoute(source, recipient, rest...; introduced=false, estimator=:auto)

Whether all consecutive links in the ordered route occurred in one history,
given that all specified episodes exist. Each argument is a person (first
follow-up episode) or a tuple `(person, episode)`. Use `(person, 0)` for an
episode already active at entry, only at the start of the route. Set
`introduced=true` to also require the first episode to have an outside
source. A history's event order determines source eligibility at ties.
"""
function TransmissionRoute(source,recipient,rest...;introduced::Bool=false,estimator::Symbol=:auto)
  route = map(_route_episode,(source,recipient,rest...))
  allunique(route) && all(i -> route[i][1] != route[i-1][1] && route[i][2] > 0,2:length(route)) ||
    throw(ArgumentError("Use distinct episodes, changing person for every link"))
  introduced && iszero(first(route)[2]) && throw(ArgumentError("An entry episode has no incoming link"))
  return InferenceQuestion(Val(:route),(route,introduced),estimator)
end

"""
    ReproductionNumber(; from=nothing, to=nothing, cutoff=nothing, estimator=:auto)

Realized direct child acquisitions through `cutoff` per episode acquired
in `(from, to]`, averaging equally over episodes in each nonempty cohort.
Omitting `from` includes all follow-up acquisitions. `to` defaults to
`cutoff`. The default cutoff is the end of fixed follow-up or, for a
one-pass fit, the final recorded event in each history. A one-pass fit
counts only the acquisitions represented in the fitted case series.
Entry episodes are excluded from the cohort. Episodes still active at the
cutoff can have later children. A draw with an empty cohort is undefined.
For a renewal-model reproduction number, see [`estimate_Rt`](@ref).
"""
function ReproductionNumber(;from=nothing,to=nothing,cutoff=nothing,estimator::Symbol=:auto)
  all(t -> t === nothing || t isa Real && isfinite(t),(from,to,cutoff)) ||
    throw(ArgumentError("Supply finite cohort limits and cutoff"))
  stop = to === nothing ? cutoff : to
  (from === nothing || stop === nothing || from < stop) &&
    (to === nothing || cutoff === nothing || to <= cutoff) ||
    throw(ArgumentError("Use an increasing cohort interval ending on or before the cutoff"))
  return InferenceQuestion(Val(:reproduction),(from,to,cutoff),estimator)
end

"""Value of an estimated parameter, using its prior name or the name shown in `summary`."""
ParameterValue(name::Symbol) = InferenceQuestion(:parameter,name)

"""Value of the named clock parameter. Use `:λ` for the one-pass absolute JC69 rate."""
ClockRate(name::Symbol=:clock) = ParameterValue(name)

function _question_label(q)
  q.kind === :parameter && return string(q.parameter)
  q.kind === :callback && return q.detail.label
  q.kind === :introductions && return "introduction count"
  if q.kind === :route
    route,introduced = q.detail
    episodes = join((string(i,"#",n) for (i,n) in route)," → ")
    return introduced ? "outside → "*episodes : episodes
  end
  if q.kind === :reproduction
    from,to,cutoff = q.detail
    all(isnothing,q.detail) && return "realized reproduction"
    return "realized reproduction ($(something(from,"start")), $(something(to,cutoff,"cutoff"))] through $(something(cutoff,"end"))"
  end
  label = string(q.kind,"(",q.person)
  if q.kind in (:date,:order,:source)
    label *= string("#",q.episode)
  end
  if q.kind === :order
    label *= string(", ",q.other,"#",q.other_episode)
  elseif q.kind === :source
    label *= string(" from ",q.other == 0 ? "outside" : q.other)
  end
  q.time === nothing || (label *= string(" at ",q.time))
  return label*")"
end
