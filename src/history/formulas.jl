# Keeping the names in the type lets the inner pair loop read fields
# of the parameter tuple without dynamic symbol lookup.
struct _RateTerm{T,K,Powers}
  powers::K
  scale::Float64
  coefficient::T
  function _RateTerm(powers,scale,coefficient)
    new{typeof(coefficient),typeof(powers),powers}(powers,scale,coefficient)
  end
end
_rate_term(powers, x::Real) = _RateTerm(powers, _checked_rate(x), 1.0)
_rate_term(powers, x) = _RateTerm(powers, 1.0, x)

"""
    RateFormula(name::Symbol)

A named nonnegative parameter in a transition rate. Use sums, products
and small nonnegative integer powers. Individual coefficients can be
numbers or vectors and pair coefficients can be numbers or matrices
indexed by source and then recipient. A [`LocalRate`](@ref) can supply a
coefficient that depends on endpoint states, the period or other parameters.

```julia
weights = [0.0 1.0; 1.0 0.0]
risk = SourceRates(RateFormula(:outside), RateFormula(:beta) * weights)
disease = SIS(risk, RateFormula(:gamma))
parameters = (outside=0.05, beta=0.2, gamma=0.4)
```

The parameter must be finite and nonnegative even for a transition
that is never reached. During fitting, negative values have zero
support. Prefer priors on the intended range. A prior extending below
zero contributes only its nonnegative mass to an importance integral.

Simulation and [`logtarget`](@ref) evaluate the formula directly.
[`prepare_rates`](@ref) can separate its coefficients from the named
parameters for repeated calculations on one history. Declare the inputs
of each local coefficient for that optimization. Scalar factors are combined
as Float64 during construction. Rescale them if the product would underflow.
"""
struct RateFormula{T<:Tuple}
  terms::T
  function RateFormula(ts::T) where T<:Tuple
    1 <= length(ts) <= 64 || throw(ArgumentError("Use between one and 64 rate terms"))
    all(t -> t isa _RateTerm, ts) || throw(ArgumentError("Expected rate terms"))
    return new{T}(ts)
  end
end
RateFormula(k::Symbol) = RateFormula((_rate_term((k,), 1.0),))

# This support is part of the formula, independent of which transitions
# a particular history visits. Never catch and suppress arbitrary callback
# errors or treat a representational underflow as an impossible proposal.
_formula_support(r,p) = true
_formula_support(r::SourceRates,p) = _formula_support(r.external,p) && _formula_support(r.pair,p)
_formula_support(r::FactorizedRates,p) =
  _formula_support(r.recipient,p) && _formula_support(r.source,p)
function _formula_support(r::RateFormula,p)
  for term in r.terms, k in term.powers
    0 <= getproperty(p,k) < Inf || return false
  end
  return true
end
_formula_support(m::EpidemicModel,p) = all(r -> _formula_support(r,p),values(m.rates))

const _RateFeature = Union{Real,AbstractVector,AbstractMatrix,LocalRate}
_as_formula(x::_RateFeature) = RateFormula((_rate_term((), x),))

function _product(a::_RateTerm, b::_RateTerm)
  # Never broadcast a scalar over a matrix during construction. This
  # also lets a sparse matrix retain its exact set of possible parents.
  x, y = a.coefficient, b.coefficient
  c = if x isa Real
    y
  elseif y isa Real
    x
  else
    throw(ArgumentError("Precompute the product of two features or use one LocalRate"))
  end
  powers = Tuple(sort!(Symbol[a.powers..., b.powers...]))
  scale = _checked_rate(a.scale * b.scale)
  if iszero(scale) && a.scale > 0 && b.scale > 0
    throw(DomainError((a.scale,b.scale), "Product of rate factors rounds to zero. Rescale the factors."))
  end
  return _RateTerm(powers, scale, c)
end

Base.:+(a::RateFormula, b::RateFormula) = RateFormula((a.terms..., b.terms...))
function Base.:*(a::RateFormula, b::RateFormula)
  length(a.terms) * length(b.terms) <= 64 || throw(ArgumentError("Too many rate terms"))
  return RateFormula(Tuple(_product(x,y) for x in a.terms for y in b.terms))
end
Base.:+(a::RateFormula, b::_RateFeature) = a + _as_formula(b)
Base.:+(a::_RateFeature, b::RateFormula) = _as_formula(a) + b
Base.:*(a::RateFormula, b::_RateFeature) = a * _as_formula(b)
Base.:*(a::_RateFeature, b::RateFormula) = _as_formula(a) * b
function Base.:^(a::RateFormula, n::Integer)
  0 <= n <= 8 || throw(ArgumentError("Use nonnegative integer powers of at most eight"))
  x = _as_formula(1.0)
  for _ in 1:n
    x = x * a
  end
  return x
end

function _validate_formula(r, n, pair)
  for t in r.terms
    x = t.coefficient
    if x isa LocalRate
      pair ? _validate_pair(x,n) : _validate_rate(x,n)
      continue
    end
    x isa Real && continue
    if pair
      x isa AbstractMatrix && size(x) == (n,n) ||
        throw(DimensionMismatch("Expected one coefficient per source and recipient"))
    else
      x isa AbstractVector && length(x) == n ||
        throw(DimensionMismatch("Expected one coefficient per person"))
    end
  end
end
_validate_rate(r::RateFormula, n) = _validate_formula(r, n, false)
_validate_pair(r::RateFormula, n) = _validate_formula(r, n, true)
_local_rate(::RateFormula) = true
_local_pair(::RateFormula) = true

function _cache_rate(r::RateFormula, caches)
  return RateFormula(map(t -> _RateTerm(t.powers, t.scale, _cache_rate(t.coefficient, caches)), r.terms))
end

function _sparse_pairs(r::RateFormula)
  length(r.terms) == 1 || return nothing
  return _sparse_pairs(first(r.terms).coefficient)
end

# Multiplication order should not discard a small weight before it
# meets a large feature. Widen only on extreme intermediate products.
function _wide_term(t,p,feature)
  v = BigFloat(t.scale) * BigFloat(feature)
  for key in t.powers
    v *= _checked_rate(getproperty(p,key))
  end
  return _checked_rate(v)
end
@inline function _term_value(t::_RateTerm{T,K,Powers}, p, feature) where {T,K,Powers}
  w = t.scale
  for key in Powers
    x = _checked_rate(getproperty(p,key))
    product = w*x
    if !isfinite(product) || (product < floatmin(Float64) && w > 0 && x > 0)
      return _wide_term(t,p,feature)
    end
    w = product
  end
  rate = w*feature
  iszero(rate) && w > 0 && feature > 0 && return _wide_term(t,p,feature)
  return rate
end

# Keep short, heterogeneous coefficient tuples in the inner loop.
# An existing accumulator can also carry the residual or the exact sum.
# Preserve the declared order of the additions for every formula.
@inline function _formula_sum(f,terms,initial=0.0)
  n = length(terms)
  n > 4 && return foldl(f,terms;init=initial)
  v = f(initial,terms[1])
  n == 1 && return v
  v = f(v,terms[2])
  n == 2 && return v
  v = f(v,terms[3])
  n == 3 && return v
  return f(v,terms[4])
end

@inline function (r::RateFormula)(p, pop, i, states, period)
  @inline function combine(total,t)
    total + _term_value(t, p, _individual_rate(t.coefficient, p, pop, i, states, period))
  end
  value = _formula_sum(combine,r.terms)
  return _checked_rate(value)
end
@inline function (r::RateFormula)(p, pop, i, j, states, period)
  # Keep each coefficient's concrete type when combining a local
  # distance effect with one or more fixed pair matrices.
  @inline function combine(total,t)
    c = t.coefficient
    feature = c isa Real ? c : _pair_rate(c, p, pop, i, j, states, period)
    total + _term_value(t, p, feature)
  end
  value = _formula_sum(combine,r.terms)
  return _checked_rate(value)
end

@inline _bind_term(t::_RateTerm{T,K,Powers},p) where {T,K,Powers} =
  _RateTerm(Powers,t.scale,_bind_pair(t.coefficient,p))
@inline _bind_pair(r::RateFormula,p) = RateFormula(map(t -> _bind_term(t,p),r.terms))
