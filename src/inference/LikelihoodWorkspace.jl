# Scratch state belongs to a single serial likelihood stream. Returned rate and
# transmission buffers are borrowed until the next evaluation with this workspace.
mutable struct _CourseBuffers{T <: DiseaseStateSequence,R}
  transmission_rates::R
  event_rates::EventRates{T}
  event_times::Vector{Float64}
  event_order::Vector{Int}
  transmissions::Vector{Int64}
  rate_total::Base.RefValue{Float64}
  proposal_cache::Union{Nothing, TransmissionRateCache}
end

"""
    LikelihoodWorkspace(model::EpidemicModel)

Reusable scratch storage for one likelihood stream. Each chain needs its
own workspace. Conventional models never allocate network buffers. The
independent replay uses the state vector and one slot per positive exit.
"""
mutable struct LikelihoodWorkspace{S,B,A,U}
  states::Vector{Symbol}
  person::Vector{Int}
  edge::Vector{Int}
  rates::Vector{Float64}
  infectious::A
  course::B
  outcome::Symbol
  updates::U
  profile::Any
  genetics::Union{Nothing,_GeneticCache}
end

function _workspace(::Type{S}, states, course, indices, updates=nothing) where S
  return LikelihoodWorkspace{S,typeof(course),typeof(indices),typeof(updates)}(
    states, Int[], Int[], Float64[], indices, course, :pending, updates, nothing, nothing)
end

function LikelihoodWorkspace(::Type{T}, n::Integer, ::Type{M}=TNILM) where {T <: DiseaseStateSequence,M <: AbstractILM}
  pairs = M == ILM ? nothing : TransmissionRates(n)
  buffers = _CourseBuffers{T,typeof(pairs)}(pairs, EventRates{T}(Int64(n)), Float64[],
                                           Int[], Int64[], Ref(0.0), nothing)
  return _workspace(T, fill(State_S, n), buffers, Int[], buffers.event_rates.table)
end

function _event_order!(workspace::LikelihoodWorkspace{T}, events::Events{T}) where T
  n = individuals(events)
  states = _destinations(T)
  count = n * length(states)
  changed = length(workspace.course.event_times) != count
  resize!(workspace.course.event_times, count)
  for (j, state) in enumerate(states), i in 1:n
    k = i + (j-1)*n
    time = _time_key(events[state][i])
    # Check values as well as identity: callers may edit an Events vector in place.
    if changed || !isequal(workspace.course.event_times[k], time)
      workspace.course.event_times[k] = time
      changed = true
    end
  end
  if changed
    resize!(workspace.course.event_order, count)
    sortperm!(workspace.course.event_order, workspace.course.event_times)
  end
  return workspace.course.event_order
end


function _proposal_cache!(workspace::LikelihoodWorkspace, n::Integer)
  workspace.course.transmission_rates === nothing && return nothing
  cache = workspace.course.proposal_cache
  if cache === nothing
    cache = TransmissionRateCache(n)
    workspace.course.proposal_cache = cache
  else
    fill!(cache.external, nothing)
    fill!(cache.internal, nothing)
  end
  return cache
end
