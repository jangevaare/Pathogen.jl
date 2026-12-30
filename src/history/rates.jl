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

# A source-aware acquisition can contain several nested rate arrays.
# Validate supplied numbers once when compiling the process. A callback
# can only be checked later, when its inputs are available.
function _check_inputs(rates::SourceRates)
  _check_inputs(rates.external)
  _check_inputs(rates.pair)
end

function _check_inputs(rates::FactorizedRates)
  _check_inputs(rates.recipient)
  _check_inputs(rates.source)
end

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
    ILM(population, disease; initial, window, changes=[])
    TNILM(population, disease; initial, window, changes=[], tnprior=nothing)
    PhyloILM(population, disease; initial, window, genetics, kwargs...)

Build an epidemic model from a roster and an editable [`DiseaseProcess`](@ref).
Supply the state of every person at entry in roster order. The pair
`window=(start, stop)` sets the period of follow-up. The model takes a
snapshot of the disease process, so changing its rates later leaves a
completed study intact.

With `conditioning=:fixed` the process runs over the entire window. To
condition on a first jump and stop scoring at the last, pass
`conditioning=:first_event`. This concerns the likelihood, independently of
surveillance. Sequence fits use [`GeneticData`](@ref).

Each rate is a number, a vector indexed by person or a function
`(parameters, population, person, states, period) -> rate`. For an
acquisition, [`SourceRates`](@ref) separates outside pressure and
exposure from each other person. Use this form for TNILM and PhyloILM.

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
    EpidemicModel(population, disease; initial, window,
                  transmission=:retain, genetics=nothing, observations=nothing, ...)

Construct the same continuous-time epidemic model with different treatments
of transmission. The default retains one source per acquisition. Use
`transmission=:marginal` to integrate out the sources, including when the
hazard has no pair decomposition. Genetic evidence requires retained links.
`observations` specifies the observation law. Supply the actual records to
[`MCMC`](@ref) or use [`observe`](@ref) to generate them.

For example, `SIS(SourceRates(0.1, contacts), 0.5)` describes acquisition
from outside or from an infectious contact, followed by recovery at rate
0.5 and an immediate return to susceptibility.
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
  conditioning in (:fixed, :first_event) || throw(ArgumentError("Use :fixed or :first_event conditioning"))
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
    M !== ILM && tnprior isa TransmissionNetworkPrior ||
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
  return _workspace(DiseaseGraph, copy(m.initial), indices, _RateTable())
end

function _reset!(work::LikelihoodWorkspace, m)
  length(work.states) == length(m.initial) || throw(DimensionMismatch("Workspace size differs from roster"))
  copyto!(work.states, m.initial)
  return work
end

_period(m, t) = 1 + searchsortedlast(m.changes, _time_key(t))

@noinline _rate_error(x,message) = throw(DomainError(x,message))
@inline function _checked_rate(x::Real)::Float64
  r = Float64(x)
  (r >= 0.0) & isfinite(r) || _rate_error(x, "Rates must be finite and nonnegative")
  iszero(r) && !iszero(x) && _rate_error(x, "Rate rounds to zero. Rescale the units.")
  return r
end

_individual_rate(r::Real, p, pop, i, states, period) = _checked_rate(r)
_individual_rate(r::AbstractVector, p, pop, i, states, period) = _checked_rate(r[i])
_individual_rate(r, p, pop, i, states, period) = _checked_rate(r(p, pop, i, states, period))

_pair_rate(w::AbstractMatrix, p, pop, i, j, states, period) = _checked_rate(w[j, i])
@inline _pair_rate(w, p, pop, i, j, states, period) = _checked_rate(w(p, pop, i, j, states, period))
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
  infectious = _infectious_filter(m.graph.infectious)
  for j in (use_active ? indices : _candidates(r, i, states))
    i != j && (use_active || _is_infectious(infectious,states[j])) || continue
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

# Most processes have one infectious state. Hoist that check out of
# candidate loops, retaining set membership for more general graphs.
_infectious_filter(states) = length(states) == 1 ? only(states) : states
_is_infectious(infectious::Symbol,state) = infectious === state
_is_infectious(infectious,state) = state in infectious

_source_sum(r, m, p, states, period) = nothing
function _source_sum(r::SourceRates{E,P,Nothing}, m, p, states, period) where {E,P<:FactorizedRates}
  total, smallest = 0.0, Inf
  infectious = _infectious_filter(m.graph.infectious)
  for j in eachindex(states)
    if _is_infectious(infectious,states[j])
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
    infectious = _infectious_filter(m.graph.infectious)
    for j in _candidates(r, i, states)
      if i != j && _is_infectious(infectious,states[j])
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
  active = _infectious_filter(infectious)
  for j in eachindex(states)
    _is_infectious(active,states[j]) && push!(indices, j)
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
    LocalRate(f, values::Matrix; parameters)

An individual rate reads at most `states[i]`. A pair rate can also read
`states[j]`. Use a bare callback for dependencies on other people.

For a reusable feature, list the parameters it reads, e.g.
`LocalRate(kernel; parameters=(:range,), states=false, period=false, cache=4096)`.
The callback receives only the listed parameters. Specify `parameters=()`
for fixed inputs. Disabled arguments are passed as `nothing`. Without a
declaration the original callback signature and arguments are unchanged.

For a pair covariate with many repeated values, use the matrix form,
for example `LocalRate((p,d) -> exp(-p.decay*d), distances; parameters=:decay)`.
It takes a snapshot of a square matrix of immutable scalar values.
For source `j` and recipient `i`, the callback receives the declared
parameters and `values[j,i]`. It must depend only on these arguments.
A chain computes a weight once per distinct value it encounters, until
the declared parameters change. This requires one index per pair and
one cached weight per distinct value. For sparse or mostly unique data,
consider the ordinary pair callback.

For the ordinary callback, a positive `cache` bounds the number of
stored values per rate, per chain.
The key includes the roster indices, declared parameters, endpoint states
and period. The population and captured data must stay fixed during a run.
Simulation and each call to `iterate!` start with fresh caches.
[`logtarget`](@ref) evaluates the original function for comparison.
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

"""
    ILM(population, disease::DiseaseProcess; initial, window, observations=nothing, changes=[])

Take a snapshot of the process for this study. `initial` names one state
per person at the start of `window`. Use `changes` to list the times when
scheduled rates change. The first period is 1. To retain transmission
links use [`TNILM`](@ref), or [`PhyloILM`](@ref) with genetic evidence.
"""
function ILM(pop::Population, disease::DiseaseProcess; initial, window, kwargs...)
  graph, rates = _compile_process(disease)
  return EpidemicModel(ILM, graph, pop, initial, window, rates; kwargs...)
end

"""Build a model retaining one origin for each acquisition. See [`ILM`](@ref)."""
function TNILM(pop::Population, disease::DiseaseProcess; initial, window, kwargs...)
  graph, rates = _compile_process(disease)
  return EpidemicModel(TNILM, graph, pop, initial, window, rates; kwargs...)
end

"""Build a model retaining origins and a sequence model. See [`GeneticData`](@ref)."""
function PhyloILM(pop::Population, disease::DiseaseProcess; initial, window, genetics, kwargs...)
  graph, rates = _compile_process(disease)
  return EpidemicModel(PhyloILM, graph, pop, initial, window, rates; genetics=genetics, kwargs...)
end

function EpidemicModel(pop::Population, disease::DiseaseProcess; kwargs...)
  graph, rates = _compile_process(disease)
  return EpidemicModel(pop, graph, rates; kwargs...)
end

"""Construct a history with the entry states and time window of this study."""
History(model::EpidemicModel, events=Event[]; kwargs...) =
  History(model.graph, model.initial, model.window, events; kwargs...)

"""
    generator(model, parameters, person, states, period=1)

Inspect instantaneous rates of change for one person. Rows are starting
states and columns are destinations, both in `model.graph.states` order.
For each row put this person in that state and hold the rest of the roster
fixed. Parallel causes add. The diagonal is the negative total exit rate.
This snapshot describes one person at a time. A joint roster has a larger
state space.
"""
function generator(model::EpidemicModel, parameters, person::Integer, states, period::Integer=1)
  graph = model.graph
  length(states) == length(model.initial) ||
    throw(DimensionMismatch("Supply the current state of every person"))
  1 <= person <= length(states) || throw(ArgumentError("Unknown person $person"))
  1 <= period <= length(model.changes)+1 || throw(ArgumentError("Unknown rate period $period"))
  snapshot = _initial(graph, states)
  rates, exits = _focal_rates!(snapshot, model, parameters, person, period)
  matrix = zeros(length(graph.states), length(graph.states))
  for (edge, rate) in zip(graph.transitions, rates)
    matrix[graph.state_index[edge.from], graph.state_index[edge.to]] += rate
  end
  for k in eachindex(exits)
    matrix[k, k] = -exits[k]
  end
  return matrix
end
