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

struct _DeclaredRate{F,K,C}
  f::F
  parameters::K
  states::Bool
  period::Bool
  capacity::Int
  cache::C
end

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
function _project_rate(p, names)
  return NamedTuple{names}(map(k -> getproperty(p, k), names))
end

function _reserve!(c, capacity, key, value)
  # Discard the oldest entry when the table fills. Never allocate a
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

function _feature(r, p, pop, i, j, states, period)
  q = _project_rate(p, r.parameters)
  s = r.states ? _LocalStates(states, i, j) : nothing
  k = r.period ? period : nothing
  c = r.cache
  if c !== nothing
    isbits(q) || throw(ArgumentError("Use immutable scalar parameters for a cached rate"))
    # The parameter tuple is shared by the entire table. Changing even
    # one declared parameter invalidates every entry, including on rollback.
    # A callback can distinguish bit patterns that compare equal as values.
    if c.parameters !== q
      empty!(c.values)
      empty!(c.order)
      c.next = 1
      c.parameters = q
    end
    key = (i, j, r.states ? states[i] : :unused,
           r.states && j > 0 ? states[j] : :unused, r.period ? period : 0)
    cached = get(c.values, key, nothing)
    cached === nothing || return cached
  end
  value = j == 0 ? r.f(q, pop, i, s, k) : r.f(q, pop, i, j, s, k)
  rate = _checked_rate(value)
  c === nothing && return rate
  return _reserve!(c, r.capacity, key, rate)
end

(r::_DeclaredRate)(p, pop, i, states, period) = _feature(r, p, pop, i, 0, states, period)
(r::_DeclaredRate)(p, pop, i, j, states, period) = _feature(r, p, pop, i, j, states, period)

_cache_rate(r) = _cache_rate(r, IdDict())
_cache_rate(r, caches) = r
function _cache_rate(r::LocalRate{<:_DeclaredRate}, caches)
  x = r.f
  x.capacity == 0 && return r
  # One declaration may appear in several formula terms or transitions.
  # Its capacity and values belong to the declaration within this invocation.
  return get!(caches, r) do
    LocalRate(_DeclaredRate(x.f, x.parameters, x.states, x.period, x.capacity, _FeatureCache()))
  end
end
_cache_rate(r::FactorizedRates, caches) =
  FactorizedRates(_cache_rate(r.recipient, caches), _cache_rate(r.source, caches))
_cache_rate(r::SourceRates, caches) =
  SourceRates(_cache_rate(r.external, caches), _cache_rate(r.pair, caches), r.candidates)

function _with_rate_cache(m::EpidemicModel)
  caches = IdDict()
  rates = NamedTuple{keys(m.rates)}(map(r -> _cache_rate(r, caches), values(m.rates)))
  return _model_with(m; rates=rates)
end
