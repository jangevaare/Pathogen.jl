"""
    FactorizedRates(recipient, source)

Pair rate `recipient[i] * source[j]`. Each argument is an individual rate
as in [`EpidemicModel`](@ref). The sum over eligible sources is computed
once per interval when the full product applies. The factors and each
positive pair rate must be representable as finite nonzero Float64 values.
"""
struct FactorizedRates{A,B}
  recipient::A
  source::B
end

"""
    SourceRates(external, pair; candidates=nothing)

A decomposed acquisition hazard. Supply an individual external rate and a
matrix `pair[j,i]`, a callable `pair(p, pop, i, j, states, period)`, or
[`FactorizedRates`](@ref). The recipient is `i` and the source is `j`.
Self-transmission is excluded. Only people in infectious states contribute.

An optional vector `candidates[i]` lists every potential source of `i`
over all histories and periods. Omitted pairs must be structural zeros.
"""
struct SourceRates{E,P,C}
  external::E
  pair::P
  candidates::C
end
SourceRates(external, pair; candidates=nothing) = SourceRates(external, pair, candidates)

_sparse_pairs(x) = nothing
_sparse_pairs(x::SparseMatrixCSC) = x

_validate_pair(r, n) = nothing
function _validate_pair(r::AbstractMatrix, n)
  size(r) == (n, n) || throw(DimensionMismatch("Expected one pair rate per source and recipient"))
end
function _validate_pair(r::FactorizedRates, n)
  _validate_rate(r.recipient, n)
  _validate_rate(r.source, n)
end

function _validate_rate(r::SourceRates, n)
  _validate_pair(r.pair, n)
  _validate_rate(r.external, n)
  if r.candidates !== nothing
    length(r.candidates) == n || throw(DimensionMismatch("Expected one candidate set per recipient"))
    for js in r.candidates
      allunique(js) && all(j -> j isa Integer && 1 <= j <= n, js) ||
        throw(ArgumentError("Source candidates must be distinct roster indices"))
    end
  end
end

function _validate_rate(r, n)
  r isa AbstractVector && length(r) != n && throw(DimensionMismatch("Expected one rate per person"))
  r isa Real && _checked_rate(r)
  return nothing
end

"""
    EpidemicModel(ILM, graph, population, initial, window, rates; changes=[])
    EpidemicModel(TNILM, graph, population, initial, window, rates; changes=[], tnprior=nothing)
    EpidemicModel(PhyloILM, graph, population, initial, window, rates; genetics, kwargs...)

With `conditioning=:fixed` the process runs over the entire window. To
condition on a first jump and stop scoring at the last, pass
`conditioning=:legacy`. This concerns the likelihood, independently of
surveillance. Sequence fits use [`GeneticData`](@ref).

Define a piecewise-constant process on a finite window. Supply a named tuple
with one rate per transition. A rate is a number, a vector indexed by person,
or a function `(parameters, population, i, states, period) -> rate`. Acquisition
rates can instead use [`SourceRates`](@ref), required for TN-ILM.

Callbacks must be deterministic and read-only. Rates can change at a jump
or at one of the strictly increasing `changes` inside the window. Period 1
starts at the left endpoint. Each change takes effect at that instant.
Continuous variation within these intervals is unsupported. Source
assignments cannot affect subsequent hazards or observations.
"""
struct EpidemicModel{M<:AbstractILM,P,R,N,G,O}
  graph::DiseaseGraph
  population::P
  initial::Vector{Symbol}
  window::Tuple{Float64,Float64}
  rates::R
  changes::Vector{Float64}
  tnprior::N
  conditioning::Symbol
  genetics::G
  observations::O
end

function _build_model(::Type{M}, graph, pop::P, initial, window, rates::R, changes,
                      tnprior::N, conditioning, genetics::G, observations::O) where {M,P,R,N,G,O}
  return EpidemicModel{M,P,R,N,G,O}(graph, pop, initial, window, rates, changes, tnprior,
                                   conditioning, genetics, observations)
end

# Internal views only change validated inputs. In particular a one-pass
# analysis uses the dates of the current draw for its replay interval.
function _model_with(m::EpidemicModel{M}; rates=m.rates, window=m.window,
                     observations=m.observations, genetics=m.genetics) where M
  rates === m.rates && window === m.window && observations === m.observations &&
    genetics === m.genetics && return m
  return _build_model(M, m.graph, m.population, m.initial, window, rates, m.changes,
                      m.tnprior, m.conditioning, genetics, observations)
end

"""
    EpidemicModel(population, disease, rates; initial, window,
                  transmission=:retain, genetics=nothing, observations=nothing, ...)
    ILM(population, disease, rates; initial, window, ...)
    TNILM(population, disease, rates; initial, window, ...)
    PhyloILM(population, disease, rates; initial, window, genetics, ...)

Construct the same continuous-time epidemic model with different treatments
of transmission. The default retains one source per acquisition. Use
`transmission=:marginal` to integrate out the sources, including when the
hazard has no pair decomposition. Genetic evidence requires retained links.
`observations` specifies the observation law. Supply the actual records to
[`MCMC`](@ref) or use [`observe`](@ref) to generate them.

`disease` can be a preset such as `SIR`, `:SIS`, `:SIRS` or `:SEIRS`,
or a [`DiseaseGraph`](@ref).
Set `initial` explicitly so that reordering state declarations is harmless.
"""
function EpidemicModel(pop::Population, disease, rates; initial, window,
                       transmission::Symbol=:retain, genetics=nothing, kwargs...)
  transmission in (:marginal, :retain) ||
    throw(ArgumentError("Choose :marginal or :retain for transmission"))
  family = transmission === :marginal ? ILM : genetics === nothing ? TNILM : PhyloILM
  return EpidemicModel(family, disease, pop, initial, window, rates; genetics=genetics, kwargs...)
end

for family in (ILM, TNILM, PhyloILM)
  @eval function (::Type{$family})(pop::Population, disease, rates; initial, window, kwargs...)
    return EpidemicModel($family, disease, pop, initial, window, rates; kwargs...)
  end
end

EpidemicModel(family::Type{<:AbstractILM}, name::Symbol, pop::Population, initial,
              window, rates::NamedTuple; kwargs...) =
  EpidemicModel(family,DiseaseGraph(name),pop,initial,window,rates;kwargs...)

function EpidemicModel(::Type{M}, graph::DiseaseGraph, pop::Population, initial,
                       window, rates::NamedTuple; changes=Float64[], tnprior=nothing,
                       conditioning::Symbol=:fixed, genetics=nothing, observations=nothing) where M<:AbstractILM
  M in (ILM, TNILM, PhyloILM) || throw(ArgumentError("Expected ILM, TNILM or PhyloILM"))
  conditioning in (:fixed, :legacy) || throw(ArgumentError("Use :fixed or :legacy conditioning"))
  M === PhyloILM || genetics === nothing || throw(ArgumentError("Genetic data require PhyloILM"))
  n = individuals(pop)
  length(initial) == n || throw(DimensionMismatch("One initial state per person is required"))
  states, span = _initial(graph, initial), _window(window)
  if M === PhyloILM
    genetics === nothing && throw(ArgumentError("PhyloILM requires GeneticData"))
    _validate_genetics(genetics, graph, states, span)
  end
  breaks = Float64[_time_key(Float64(t)) for t in changes]
  issorted(breaks) && allunique(breaks) && all(t -> span[1] < t < span[2], breaks) ||
    throw(ArgumentError("Changes must be strictly increasing within the window"))
  names = Tuple(t.name for t in graph.transitions)
  length(rates) == length(names) && all(k -> haskey(rates, k), names) ||
    throw(ArgumentError("Supply one rate for each transition name"))
  ordered = NamedTuple{names}(map(k -> getproperty(rates, k), names))
  for (edge, r) in zip(graph.transitions, values(ordered))
    if r isa SourceRates
      edge.acquisition || throw(ArgumentError("Only acquisitions have transmission sources"))
    elseif edge.acquisition && M !== ILM
      throw(ArgumentError("A source-aware model requires a decomposition for each acquisition"))
    end
    _validate_rate(r, n)
  end
  if tnprior !== nothing
    M !== ILM && tnprior isa TNPrior ||
      throw(ArgumentError("A transmission network prior requires TNILM or PhyloILM"))
    _check_network_prior(tnprior, n)
  end
  return _build_model(M, graph, pop, states, span, ordered, breaks, tnprior,
                      conditioning, genetics, observations)
end

function Base.show(io::IO, m::EpidemicModel{M}) where M
  print(io, M, " with ", individuals(m.population), " individuals and ", m.graph)
end

function LikelihoodWorkspace(m::EpidemicModel)
  needs_indices(r) = r isa SourceRates && r.candidates === nothing &&
                     !(r.pair isa FactorizedRates) && _sparse_pairs(r.pair) === nothing
  indices = any(needs_indices, values(m.rates)) ? Int[] : nothing
  return _workspace(DiseaseGraph, copy(m.initial), nothing, indices, _RateTable())
end

function _reset!(work::LikelihoodWorkspace, m)
  length(work.states) == length(m.initial) || throw(DimensionMismatch("Workspace size differs from roster"))
  copyto!(work.states, m.initial)
  return work
end

_period(m, t) = 1 + searchsortedlast(m.changes, _time_key(t))

function _checked_rate(x::Real)::Float64
  r = Float64(x)
  0.0 <= r < Inf || throw(DomainError(x, "Rates must be finite and nonnegative"))
  iszero(r) && !iszero(x) && throw(DomainError(x, "Rate rounds to zero. Rescale the units."))
  return r
end

_individual_rate(r::Real, p, pop, i, states, period) = _checked_rate(r)
_individual_rate(r::AbstractVector, p, pop, i, states, period) = _checked_rate(r[i])
_individual_rate(r, p, pop, i, states, period) = _checked_rate(r(p, pop, i, states, period))

_pair_rate(w::AbstractMatrix, p, pop, i, j, states, period) = _checked_rate(w[j, i])
_pair_rate(w, p, pop, i, j, states, period) = _checked_rate(w(p, pop, i, j, states, period))
function _pair_rate(w::FactorizedRates, p, pop, i, j, states, period)
  a = _individual_rate(w.recipient, p, pop, i, states, period)
  b = _individual_rate(w.source, p, pop, j, states, period)
  product = a*b
  if iszero(product) && a > 0 && b > 0
    throw(DomainError((a,b), "Pair rate rounds to zero. Rescale the units."))
  end
  return product
end

_add_individual_exit(total, r, p, pop, i, states, period, sign) =
  _add_rate(total, sign * _individual_rate(r, p, pop, i, states, period))
_add_pair_exit(total, w, p, pop, i, j, states, period, sign) =
  _add_rate(total, sign * _pair_rate(w, p, pop, i, j, states, period))

# For a difference of exit rates, keep external and pair terms separate.
# Subtracting rounded hazards can erase a small change in exposure.
function _add_exit(total, m, p, states, period, r, i, sign, indices=nothing)
  local_rate = r isa SourceRates ? r.external : r
  total = _add_individual_exit(total, local_rate, p, m.population, i, states, period, sign)
  r isa SourceRates || return total
  use_active = indices !== nothing && r.candidates === nothing && _sparse_pairs(r.pair) === nothing
  for j in (use_active ? indices : _candidates(r, i, states))
    _eligible(m, states, i, j) || continue
    total = _add_pair_exit(total, r.pair, p, m.population, i, j, states, period, sign)
  end
  return total
end

function _candidates(r, i, states)
  r.candidates === nothing || return r.candidates[i]
  matrix = _sparse_pairs(r.pair)
  if matrix !== nothing
    return view(rowvals(matrix), nzrange(matrix, i))
  end
  return eachindex(states)
end
_eligible(m, states, i, j) = i != j && states[j] in m.graph.infectious

_source_sum(r, m, p, states, period) = nothing
function _source_sum(r::SourceRates{E,P,Nothing}, m, p, states, period) where {E,P<:FactorizedRates}
  total, smallest = 0.0, Inf
  for j in eachindex(states)
    if states[j] in m.graph.infectious
      w = _individual_rate(r.pair.source, p, m.population, j, states, period)
      total += w
      w > 0 && (smallest = min(smallest,w))
    end
  end
  # Individual products can remain finite even if the unscaled sum overflows.
  return isfinite(total) ? (total,smallest) : nothing
end

_hazard(r, m, p, i, states, period, mass, indices) = _individual_rate(r, p, m.population, i, states, period)
function _hazard(r::SourceRates, m, p, i, states, period, mass, indices)
  pop = m.population
  value = _individual_rate(r.external, p, pop, i, states, period)
  if mass !== nothing && !(states[i] in m.graph.infectious)
    recipient = _individual_rate(r.pair.recipient, p, pop, i, states, period)
    total, smallest = mass
    (iszero(total) || iszero(recipient)) && return value
    # A large contributor can mask an unrepresentable positive pair.
    recipient * smallest > 0 ||
      throw(DomainError((recipient,smallest), "Pair rate rounds to zero. Rescale the units."))
    pooled = recipient * total
    combined = value + pooled
    # Rounding the source sum first can cause overflow when external
    # pressure is added, or hide underflow of individual pair rates.
    # In either case evaluate the original contributions below.
    if isfinite(combined) && pooled >= length(states) * floatmin(Float64)
      return combined
    end
  end
  if indices !== nothing && r.candidates === nothing && _sparse_pairs(r.pair) === nothing
    for j in indices
      j == i && continue
      value += _pair_rate(r.pair, p, pop, i, j, states, period)
    end
  else
    # Exclude self explicitly even when an infectious state has an acquisition
    # exit. Subtracting a dominant self weight can erase small positive rates.
    for j in _candidates(r, i, states)
      if _eligible(m, states, i, j)
        value += _pair_rate(r.pair, p, pop, i, j, states, period)
      end
    end
  end
  # A rounded partial sum can overflow even if the individual
  # contributions still add up to a representable rate.
  isfinite(value) && return _checked_rate(value)
  return _checked_rate(_add_exit(zero(_ExactRate), m, p, states, period, r, i, 1.0))
end

# Specialize the inner loop on one concrete rate function. The selected person
# is zero for a population step and positive for a whole-person proposal.
function _exit_rates!(work, m, p, period, person, k, r::R, indices) where {R}
  states = work.states
  from = m.graph.transitions[k].from
  recipients = person == 0 ? eachindex(states) : (person:person)
  mass = _source_sum(r, m, p, states, period)
  total = 0.0
  for i in recipients
    states[i] == from || continue
    rate = _hazard(r, m, p, i, states, period, mass, indices)
    iszero(rate) && continue
    total += rate
    push!(work.person, i)
    push!(work.edge, k)
    push!(work.rates, rate)
  end
  return total
end

function _infectious_indices!(indices, states, infectious)
  empty!(indices)
  for j in eachindex(states)
    states[j] in infectious && push!(indices, j)
  end
  return indices
end

function _rates!(work, m, p, period, person=0)
  empty!(work.person)
  empty!(work.edge)
  empty!(work.rates)
  indices = if person == 0 && work.infectious !== nothing
    _infectious_indices!(work.infectious, work.states, m.graph.infectious)
  else
    nothing
  end
  total = 0.0
  for (k, rate) in enumerate(values(m.rates))
    total += _exit_rates!(work, m, p, period, person, k, rate, indices)
  end
  isfinite(total) && return _checked_rate(total)
  return _checked_rate(sum(_ExactRate, work.rates))
end

"""
    LocalRate(f; parameters=nothing, states=true, period=true, cache=0)

An individual rate reads at most `states[i]`. A pair rate can also read
`states[j]`. Use a bare callback for dependencies on other people.

For a reusable feature, list the parameters it reads, e.g.
`LocalRate(kernel; parameters=(:range,), states=false, period=false, cache=4096)`.
The callback receives only the listed parameters. Specify `parameters=()`
for fixed inputs. Disabled arguments are passed as `nothing`. Without a
declaration the original callback signature and arguments are unchanged.

A positive `cache` bounds the number of stored values per rate, per chain.
The key includes the roster indices, declared parameters, endpoint states
and period. The population and captured data must stay fixed during a run.
Simulation, incremental replay and each call to `iterate!` start with fresh
caches. Full `replay` evaluates the unmodified function for comparison.
"""
struct LocalRate{F}
  f::F
  function LocalRate(f; parameters=nothing, states::Bool=true, period::Bool=true, cache::Integer=0)
    if parameters === nothing && states && period && cache == 0
      return new{typeof(f)}(f)
    end
    g = _declared_rate(f, parameters, states, period, cache)
    return new{typeof(g)}(g)
  end
end
(r::LocalRate)(args...) = r.f(args...)

# The RiskFunctions constructors and user-written graph hazards use the
# same edge names, eligibility and source conditioning in the reference
# likelihood. Compact one-pass rate tables specialize this calculation.
function _course_rates(rf::RiskFunctions{S}, tr=nothing, cache=nothing) where S
  function external(p, pop, i, states, period)
    value = rf.sparks(p.risk.sparks, pop, i)
    tr === nothing || (tr.external[i] = value)
    return value
  end
  spark = LocalRate(external)
  weight = LocalRate(_CoursePair(rf, tr, cache))
  pressure = SourceRates(spark, weight)
  function rate(edge)
    edge.acquisition && return pressure
    if edge.to === State_I
      return LocalRate((p, pop, i, states, period) -> rf.latency(p.risk.latency, pop, i))
    end
    return LocalRate((p, pop, i, states, period) -> rf.removal(p.risk.removal, pop, i))
  end
  names = map(edge -> edge.name, _course(S))
  return NamedTuple{names}(map(rate, _course(S)))
end

# The old constructors specify no finite observation horizon. Their clock
# can run until extinction. A one-pass score always conditions on a first
# jump and omits survival after the last, even for an empty set of events.
function _one_pass_model(family, pop, states, rf::RiskFunctions{S}, tnprior, genetics, law) where S
  graph = DiseaseGraph(S)
  initial = _initial(graph, states)
  length(initial) == individuals(pop) || throw(DimensionMismatch("Expected one initial state per person"))
  return _build_model(family, graph, pop, initial, (-Inf, Inf), _course_rates(rf),
                      Float64[], tnprior, :legacy, genetics, law)
end

# The first edge of a built-in course is acquisition. Its rate retains
# the user's RiskFunctions, also used by the specialized column operations.
_risk_functions(m) = first(values(m.rates)).pair.f.rf

"""
    EpidemicModel(family, course, pop, initial, window, rates; kwargs...)

Use a predefined course such as `SIR` in place of `DiseaseGraph(SIR)`.
A `RiskFunctions{SIR}` value can supply the rates. In that case pass
`(risk=rp,)` as parameters, where `rp` is a `RiskParameters{SIR}`.
"""
function EpidemicModel(family::Type{<:AbstractILM}, ::Type{S}, pop::Population,
                       initial, window, rates::Union{NamedTuple,RiskFunctions{S}};
                       kwargs...) where S<:DiseaseStateSequence
  hazards = rates isa NamedTuple ? rates : _course_rates(rates)
  return EpidemicModel(family, DiseaseGraph(S), pop, initial, window, hazards; kwargs...)
end
