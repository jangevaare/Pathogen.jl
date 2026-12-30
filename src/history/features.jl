# A cache belongs to one invocation on one model. Keep it out of the
# model supplied by the caller, saved histories and worker transfers.
struct _LocalStates{S} <: AbstractVector{Symbol}
  states::S
  recipient::Int
  source::Int
end
Base.size(s::_LocalStates) = size(s.states)
function Base.getindex(s::_LocalStates, i::Int)
  (i == s.recipient || i == s.source) ||
    throw(ArgumentError("This rate reads another person's state. Use a bare callback."))
  return s.states[i]
end

const _FeatureKey = Tuple{Int,Int,Symbol,Symbol,Int}
mutable struct _FeatureCache
  values::Dict{_FeatureKey,Float64}
  order::Vector{_FeatureKey}
  next::Int
  parameters::Any
end
_FeatureCache() = _FeatureCache(Dict{_FeatureKey,Float64}(), _FeatureKey[], 1, nothing)

mutable struct _ProposalFeatureCache{P}
  current::_FeatureCache
  trial::Union{Nothing,_FeatureCache}
  accepted::P
end

struct _FeatureCaches{P}
  rates::IdDict
  accepted::P
end
_FeatureCaches() = _FeatureCaches(IdDict(),nothing)

struct _DeclaredRate{F,K,C,Names,States,Period}
  f::F
  parameters::K
  states::Bool
  period::Bool
  capacity::Int
  cache::C
  function _DeclaredRate(f, names, states, period, capacity, cache)
    new{typeof(f),typeof(names),typeof(cache),names,states,period}(f,names,states,period,capacity,cache)
  end
end

# Projecting to a run-time tuple of field names allocates a NamedTuple
# for every candidate pair. The declaration is fixed for this callback.
@inline _feature_input(r::_DeclaredRate{F,K,C,Names},p) where {F,K,C,Names} =
  _project_rate(p,Names)

function _declared_rate(f, parameters, states, period, capacity)
  keys = parameters isa Symbol ? (parameters,) :
         parameters === nothing ? nothing : Tuple(parameters)
  if keys === nothing
    capacity == 0 || throw(ArgumentError("List the parameters used by a cached rate"))
  elseif !allunique(keys) || !all(k -> k isa Symbol, keys)
    throw(ArgumentError("Supply distinct parameter names"))
  end
  capacity >= 0 || throw(ArgumentError("Cache size must be nonnegative"))
  return _DeclaredRate(f, keys, states, period, Int(capacity), nothing)
end

_project_rate(p, ::Nothing) = p
@inline function _project_rate(p, names)
  return NamedTuple{names}(map(k -> getproperty(p, k), names))
end

function _reserve!(c, capacity, key, value)
  # Rotate through the entries when the table fills. Never allocate a
  # capacity-sized array up front for sparsely visited pairs.
  if length(c.order) < capacity
    push!(c.order, key)
  else
    delete!(c.values, c.order[c.next])
    c.order[c.next] = key
    c.next = c.next == capacity ? 1 : c.next + 1
  end
  c.values[key] = value
  return value
end

function _feature_parameters!(c, q)
  # A callback can distinguish bit patterns that compare equal as values.
  if c.parameters !== q
    empty!(c.values)
    empty!(c.order)
    c.next = 1
    c.parameters = q
  end
  return c
end

_feature_frame(c::_FeatureCache, r, p, q) = (_feature_parameters!(c,q),r.capacity)

function _feature_frame(c::_ProposalFeatureCache, r, p, q)
  current = c.accepted[]
  accepted = current === p ? q : _feature_input(r,current)
  if c.current.parameters !== accepted
    if c.trial !== nothing && c.trial.parameters === accepted
      c.current = c.trial
    else
      _feature_parameters!(c.current,accepted)
    end
    c.trial = nothing
  end
  q === accepted && return c.current,r.capacity
  # Rejected probes share one frame using capacity left by the current state.
  spare = r.capacity - length(c.current.values)
  iszero(spare) && return nothing,0
  c.trial === nothing && (c.trial = _FeatureCache())
  return _feature_parameters!(c.trial,q),spare
end

_store_feature!(::_FeatureCache, frame, capacity, key, rate) =
  _reserve!(frame,capacity,key,rate)

function _store_feature!(cache::_ProposalFeatureCache, frame, capacity, key, rate)
  if frame === cache.current && cache.trial !== nothing &&
     length(frame.values) + length(cache.trial.values) == capacity
    cache.trial = nothing
  end
  return _reserve!(frame,capacity,key,rate)
end

@inline function _feature(r::_DeclaredRate{F,K,C,Names,States,Period},p,pop,i,j,states,period) where
                  {F,K,C,Names,States,Period}
  q = _feature_input(r,p)
  source = something(j,0)
  s = States ? _LocalStates(states, i, source) : nothing
  k = Period ? period : nothing
  c = r.cache
  frame = nothing
  if c !== nothing
    isbits(q) || throw(ArgumentError("Use immutable scalar parameters for a cached rate"))
    frame, capacity = _feature_frame(c,r,p,q)
    if frame !== nothing
      key = (i, source, States ? states[i] : :unused,
             States && source > 0 ? states[source] : :unused, Period ? period : 0)
      cached = get(frame.values, key, nothing)
      cached === nothing || return cached
    end
  end
  value = j === nothing ? r.f(q, pop, i, s, k) : r.f(q, pop, i, j, s, k)
  rate = _checked_rate(value)
  frame === nothing && return rate
  return _store_feature!(c,frame,capacity,key,rate)
end

(r::_DeclaredRate)(p, pop, i, states, period) = _feature(r, p, pop, i, nothing, states, period)
(r::_DeclaredRate)(p, pop, i, j, states, period) = _feature(r, p, pop, i, j, states, period)

function _feature_cache(x,accepted)
  frame = _FeatureCache()
  return accepted === nothing || isempty(x.parameters) ? frame :
         _ProposalFeatureCache(frame,nothing,accepted)
end

_cache_rate(r) = _cache_rate(r, _FeatureCaches())
_cache_rate(r, caches) = r
function _cache_rate(r::LocalRate{<:_DeclaredRate}, caches)
  x = r.f
  x.capacity == 0 && return r
  # One declaration may appear in several formula terms or transitions.
  # Its capacity and values belong to the declaration within this invocation.
  return get!(caches.rates,r) do
    cache = _feature_cache(x,caches.accepted)
    LocalRate(_DeclaredRate(x.f, x.parameters, x.states, x.period, x.capacity, cache))
  end
end
_cache_rate(r::FactorizedRates, caches) =
  FactorizedRates(_cache_rate(r.recipient, caches), _cache_rate(r.source, caches))
_cache_rate(r::SourceRates, caches) =
  SourceRates(_cache_rate(r.external, caches), _cache_rate(r.pair, caches), r.candidates)

function _with_rate_cache(m::EpidemicModel, caches=_FeatureCaches())
  rates = NamedTuple{keys(m.rates)}(map(r -> _cache_rate(r, caches), values(m.rates)))
  return _model_with(m; rates=rates)
end

# A dense pair covariate may have far fewer distinct values than pairs.
# Snapshot the data, preserving exact identity (including signed zeros).
# This callback receives only the projected parameters and a single value.
struct _PairLevels{F,T}
  f::F
  indices::Matrix{Int}
  levels::Vector{T}
end
(r::_PairLevels)(p,pop,i,j,states,period) = r.f(p,r.levels[r.indices[j,i]])

function LocalRate(f,x::Matrix{T};parameters) where T
  parameters === nothing && throw(ArgumentError("List the parameters used by a pair covariate"))
  isbitstype(T) || throw(ArgumentError("Use a matrix of immutable scalar values"))
  !isempty(x) && size(x,1) == size(x,2) ||
    throw(DimensionMismatch("Use a nonempty square matrix of pair covariates"))
  slots,levels = IdDict{T,Int}(),T[]
  indices = map(x) do value
    get!(slots,value) do
      push!(levels,value)
      length(levels)
    end
  end
  return LocalRate(_PairLevels(f,indices,levels);parameters,states=false,period=false,
                   cache=length(levels))
end

_validate_pair(r::LocalRate{<:_DeclaredRate{<:_PairLevels}},n) = _validate_pair(r.f.f.indices,n)
_validate_rate(::LocalRate{<:_DeclaredRate{<:_PairLevels}},n) =
  throw(ArgumentError("Use a pair covariate for a source-recipient rate"))

# Evaluate only levels reached by eligible pairs. The cache is private to
# a chain and resets when any declared input changes.
mutable struct _LevelCache
  parameters::Any
  weights::Vector{Float64}
end
_feature_cache(r::_DeclaredRate{<:_PairLevels},accepted) =
  _LevelCache(nothing,fill(NaN,r.capacity))

@inline function _level_input(r,p)
  q = _feature_input(r,p)
  current = r.cache.parameters
  if !(current isa typeof(q) && current === q)
    isbits(q) || throw(ArgumentError("Use immutable scalar parameters for a cached rate"))
    fill!(r.cache.weights,NaN)
    r.cache.parameters = q
  end
  return q
end

@noinline function _level_miss(r,q,k)
  return r.cache.weights[k] = _checked_rate(r.f.f(q,r.f.levels[k]))
end
@inline function _level_value(r,q,i,j)
  return _level_weight(r,q,r.f.indices[j,i])
end
@inline function _level_weight(r,q,k)
  value = r.cache.weights[k]
  return isnan(value) ? _level_miss(r,q,k) : value
end
@inline _feature(r::_DeclaredRate{F,K,_LevelCache},p,pop,i,j,states,period) where {F,K} =
  _level_value(r,_level_input(r,p),i,j)

# A full pair pass has one fixed parameter vector. Resolve it outside the
# inner loop. The temporary callable does not escape this pass.
struct _BoundLevels{R,Q}
  rate::R
  parameters::Q
end
_bind_pair(r,p) = r
@inline _bind_pair(x::LocalRate{<:_DeclaredRate{F,K,_LevelCache}},p) where {F,K} =
  _BoundLevels(x.f,_level_input(x.f,p))
@inline _pair_rate(x::_BoundLevels,p,pop,i,j,states,period) =
  _level_value(x.rate,x.parameters,i,j)
