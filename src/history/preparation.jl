# Separate the monomials chosen by the user from their coefficients.
# Opaque callbacks still work with simulation and ordinary likelihoods.
_declared_feature(x,callbacks=true) = x isa Union{Real, AbstractMatrix, AbstractVector}
_declared_feature(x::LocalRate{<:_DeclaredRate},callbacks=true) = callbacks && x.f.parameters !== nothing
_declared_feature(x::RateFormula,callbacks=true) = all(t -> _declared_feature(t.coefficient,callbacks), x.terms)
_declared_feature(x::SourceRates,callbacks=true) =
  _declared_feature(x.external,callbacks) && _declared_feature(x.pair,callbacks)
_declared_feature(x::FactorizedRates,callbacks=true) =
  _declared_feature(x.recipient,callbacks) && _declared_feature(x.source,callbacks)

function _register_rate!(powers, inputs, x)
  x isa LocalRate && union!(inputs, x.f.parameters)
  push!(powers, ())
end
function _register_rate!(powers, inputs, x::RateFormula)
  for t in x.terms
    t.coefficient isa LocalRate && union!(inputs, t.coefficient.f.parameters)
    push!(powers, t.powers)
  end
end
function _register_rate!(powers, inputs, r::SourceRates)
  _register_rate!(powers, inputs, r.external)
  _register_rate!(powers, inputs, r.pair)
end
function _register_rate!(powers, inputs, r::FactorizedRates)
  a, b = Tuple[], Tuple[]
  _register_rate!(a, inputs, r.recipient)
  _register_rate!(b, inputs, r.source)
  for x in a, y in b
    push!(powers, Tuple(sort!(Symbol[x..., y...])))
  end
end

function _rate_basis(m)
  all(_declared_feature, values(m.rates)) || return nothing
  powers, inputs = Tuple[], Symbol[]
  for x in values(m.rates)
    _register_rate!(powers, inputs, x)
  end
  unique!(powers)
  length(powers) <= 64 || return nothing
  variables = sort!(unique(Symbol[k for row in powers for k in row]))
  any(k -> k in inputs, variables) && return nothing
  return (powers=powers, inputs=Tuple(inputs), variables=Tuple(variables))
end

# Keep a single unscaled vector or matrix in its native storage. Coefficients
# with the same powers can be added without materializing another matrix.
# Factoring can expose products that the original expression never
# evaluates on their own. Reserve exponent range for two scaled factors,
# their parameters, and the sum over the roster. Extreme cases go through
# ordinary replay. For callbacks check only values on eligible pairs.
function _basis_value(x)
  y = Float64(x)
  (iszero(x) || 2.0^-144 <= y <= 2.0^144) || throw(_UnstableRates())
  return y
end
_basis_feature(x::Real) = _basis_value(x)
_basis_feature(x::Vector) = _basis_array(x)
_basis_feature(x::Union{Matrix,SparseMatrixCSC}) = _basis_array(x)
function _basis_array(x)
  for y in (x isa SparseMatrixCSC ? nonzeros(x) : x)
    _basis_value(y)
  end
  return x
end
_basis_feature(x::LocalRate) = LocalRate((args...) -> _basis_value(x(args...)))
_basis_feature(x::AbstractVector) = LocalRate((p,pop,i,s,k) -> _basis_value(x[i]))
_basis_feature(x::AbstractMatrix) = LocalRate((p,pop,i,j,s,k) -> _basis_value(x[j,i]))

# Linear allocations only multiply a coefficient by one rate. Keep the
# original feature in that case, including small nonzero spatial weights.
# General polynomial preparation needs the extra exponent-range checks.
_basis_rate(r, power, pair=false, feature=_basis_feature) = isempty(power) ? feature(r) : nothing
function _basis_rate(r::RateFormula, power, pair=false, feature=_basis_feature)
  terms = Tuple(_RateTerm((), feature(t.scale), feature(t.coefficient))
                for t in r.terms if t.powers == power)
  isempty(terms) && return nothing
  if length(terms) == 1
    t = first(terms)
    t.coefficient isa Real && !pair && return t.scale
    !(t.coefficient isa Real) && t.scale == 1.0 && return t.coefficient
  end
  return RateFormula(terms)
end
function _basis_rate(r::FactorizedRates, power, pair, feature=_basis_feature)
  a, b = Tuple[], Tuple[]
  _register_rate!(a, Symbol[], r.recipient)
  _register_rate!(b, Symbol[], r.source)
  factors = FactorizedRates[]
  for x in unique!(a), y in unique(b)
    Tuple(sort!(Symbol[x..., y...])) == power || continue
    push!(factors, FactorizedRates(_basis_rate(r.recipient,x,false,feature),
                                   _basis_rate(r.source,y,false,feature)))
  end
  isempty(factors) && return nothing
  length(factors) == 1 && return first(factors)
  return LocalRate((p, pop, i, j, s, k) ->
    sum(f -> _pair_rate(f, p, pop, i, j, s, k), factors))
end
function _basis_rate(r::SourceRates, power, pair=false, feature=_basis_feature)
  spark = _basis_rate(r.external,power,false,feature)
  weights = _basis_rate(r.pair,power,true,feature)
  weights === nothing && return spark
  return SourceRates(spark === nothing ? 0.0 : spark, weights, r.candidates)
end
function _basis_model(m, power, feature=_basis_feature)
  rates = map(values(m.rates)) do x
    r = _basis_rate(x,power,false,feature)
    r === nothing ? 0.0 : r
  end
  return EpidemicModel(ILM, m.graph, m.population, m.initial, m.window,
                       NamedTuple{keys(m.rates)}(rates);
                       conditioning=m.conditioning, changes=m.changes)
end

# Retain one row per monomial so local edits can replace the affected
# hazards, including hazards that were zero before the change.
struct _RateStatistics
  exposure::Vector{Float64}
  first::Vector{Float64}
  hazard::Matrix{Float64}
  backends::Vector{Symbol}
end
_RateStatistics(n,k) = _RateStatistics(zeros(n), zeros(n), zeros(n,k), fill(:table,n))

function _record_rates!(d, b, m, h, p)
  m.conditioning === :first_event && isempty(h.events) && return
  work = LikelihoodWorkspace(m)
  table = _configure!(work.updates, m)
  states = work.states
  first_jump = m.conditioning === :first_event
  period = first_jump ? _period(m, first(h.events).time) : 1
  _fill_table!(table, m, p, work, period)
  time, stop = m.window
  exposure = _RateSum()
  for (k,e) in enumerate(h)
    while _next_change(m, period) <= e.time
      boundary = m.changes[period]
      if !first_jump
        exposure = _add_rate(exposure, _table_total(table) * (boundary - time))
      end
      time = boundary
      period += 1
      _fill_table!(table, m, p, work, period)
    end
    i, j = e.individual, m.graph.index[e.transition]
    d.hazard[b,k] = _table_rate(table, m, p, states, period, i, j)
    if first_jump
      d.first[b] = _table_total(table)
      first_jump = false
    else
      exposure = _add_rate(exposure, _table_total(table) * (e.time - time))
    end
    # The final legacy jump and a jump at the fixed endpoint leave
    # no scored interval on which to evaluate the next state's rates.
    if k < length(h.events) || (m.conditioning === :fixed && e.time < stop)
      _table_jump!(table, m, p, states, period, i, m.graph.transitions[j])
    end
    time = e.time
  end
  if m.conditioning === :fixed
    while time < stop
      boundary = min(stop, _next_change(m, period))
      exposure = _add_rate(exposure, _table_total(table) * (boundary - time))
      time = boundary
      period += 1
      time < stop && _fill_table!(table, m, p, work, period)
    end
  end
  d.exposure[b] = _value(exposure)
end

struct _UnstableRates <: Exception end
Base.showerror(io::IO, ::_UnstableRates) =
  print(io, "Unsafe rate arithmetic. Use logtarget for this history and parameter scale.")

function _positive_product(a, b)
  v = a * b
  (isfinite(v) && (v > 0 || iszero(a) || iszero(b))) || throw(_UnstableRates())
  return v
end

# Source terms are separate from the reusable exposure table. Changing an
# episode's parent can alter those terms even if every state is unchanged.
# An unassigned acquisition needs only support. A retained parent also
# needs a normalizer. Combine its terms on the log scale before forming
# the coefficient row, since the individual products can overflow.
function _add_weight(total,value,weight,assigned)
  (value > 0 && weight > 0) || return total
  return assigned ? _report_logadd(total,log(value)+log(weight)) : 0.0
end

function _origin_coefficients(r, m, p, states, period, i, parent, weight)
  spark = r isa SourceRates ? r.external : r
  external = _individual_rate(spark, p, m.population, i, states, period)
  prior = m.tnprior
  chosen = parent == 0 ? external : 0.0
  same = prior === nothing || external == 0 || prior.external[i] == weight
  total = prior === nothing ? -Inf : _add_weight(-Inf,external,prior.external[i],parent >= 0)
  if r isa SourceRates
    for j in _candidates(r, i, states)
      j == parent || prior !== nothing || continue
      _eligible(m, states, i, j) || continue
      v = _pair_rate(r.pair, p, m.population, i, j, states, period)
      j == parent && (chosen = v)
      if prior !== nothing
        same &= v == 0 || prior.internal[j,i] == weight
        total = _add_weight(total,v,prior.internal[j,i],parent >= 0)
      else
        break
      end
    end
  end
  return chosen, total, same
end

function _source_rows(m, h, p, models, links)
  links === nothing && m.tnprior === nothing && return nothing
  links === nothing || links isa AbstractVector{Transmission} ||
    throw(ArgumentError("Supply one transmission per acquisition"))
  assigned = Dict{EpisodeID,_Source}()
  if links !== nothing
    for link in links
      haskey(assigned, link.child) && throw(ArgumentError("Duplicate source assignment"))
      assigned[link.child] = link.source
    end
  end
  n, k = length(models), length(h.events)
  selected = links === nothing ? nothing : zeros(n,k)
  weighted = links === nothing || m.tnprior === nothing ? nothing : zeros(n,k)
  cancels = weighted === nothing ? nothing : trues(k)
  states = copy(m.initial)
  active = zeros(Int,length(states))
  logweight = 0.0
  for (j,e) in enumerate(h)
    edge = transition(m.graph, e.transition)
    i = e.individual
    if edge.acquisition
      period = _period(m, e.time)
      parent = links === nothing ? -1 : 0
      weight = 1.0
      if links !== nothing
        child = EpisodeID(i, e.id)
        haskey(assigned, child) || throw(ArgumentError("Missing parent of $child"))
        origin = pop!(assigned, child)
        if origin !== nothing
          parent = origin.individual
          1 <= parent <= length(states) && active[parent] == origin.id &&
            _eligible(m, states, i, parent) || throw(ArgumentError("Ineligible parent of $child"))
        end
        if m.tnprior !== nothing
          weight = parent == 0 ? m.tnprior.external[i] : m.tnprior.internal[parent,i]
          weight > 0 || throw(ArgumentError("The prior excludes this parent of $child"))
        end
      end
      lo, hi = Inf, -Inf
      for b in eachindex(models)
        r = getproperty(models[b].rates, e.transition)
        value, total, same = _origin_coefficients(r, m, p, states, period, i, parent, weight)
        selected === nothing || (selected[b,j] = value)
        if weighted !== nothing
          weighted[b,j] = total
          cancels[j] &= same
        end
        if isfinite(total)
          lo, hi = min(lo,total),max(hi,total)
          links === nothing && break
        end
      end
      if m.tnprior !== nothing && hi == -Inf
        throw(ArgumentError("No supported source for event $(e.id)"))
      end
      if weighted !== nothing && !cancels[j]
        offset = (lo+hi)/2
        logweight += log(weight) - offset
        for b in eachindex(models)
          term = weighted[b,j]
          weight = exp(term-offset)
          isfinite(weight) && (weight > 0 || term == -Inf) || throw(_UnstableRates())
          weighted[b,j] = weight
        end
      end
      active[i] = e.id
    end
    states[i] = edge.to
  end
  isempty(assigned) || throw(ArgumentError("Unexpected source assignment"))
  return links === nothing ? nothing : (selected=selected, weighted=weighted,
                                      cancels=cancels, constant=logweight)
end

# Write the log density as a constant, counts times log parameters,
# integrated hazards and a small residual sum of logs of mixed rates.
# Negative signs represent normalizing denominators.
struct PreparedRates{V,F}
  variables::V
  fixed::F
  powers::Matrix{Int}
  counts::Vector{Int}
  constant::Float64
  exposure::Vector{Float64}
  mixed::Matrix{Float64}
  signs::Vector{Int}
  backends::Vector{Symbol}
end

function Base.show(io::IO, plan::PreparedRates)
  print(io, "Prepared rates for ", plan.variables, " with ",
        length(plan.signs), " mixed log terms")
end

function _compile_rates(m, h, spec, fixed, d, origins)
  all(x -> isfinite(x) && x >= 0, d.exposure) || throw(_UnstableRates())
  vars = spec.variables
  powers = Int[count(y -> y == x, row) for x in vars, row in spec.powers]
  counts = zeros(Int,length(vars))
  constant = Ref(origins === nothing ? 0.0 : origins.constant)
  mixed = Float64[]
  signs = Int[]
  function logterm(row, sign)
    all(x -> isfinite(x) && x >= 0, row) || throw(_UnstableRates())
    first = findfirst(x -> x > 0, row)
    first === nothing && throw(ArgumentError("History or assignment has zero rate"))
    if findnext(x -> x > 0, row, first+1) === nothing
      for j in eachindex(counts)
        counts[j] += sign * powers[j,first]
      end
      constant[] += sign * log(row[first])
    else
      append!(mixed,row)
      push!(signs,sign)
    end
  end
  if m.conditioning === :first_event && !isempty(h.events)
    logterm(d.first,-1)
  end
  for (j,e) in enumerate(h)
    if origins === nothing || !transition(m.graph,e.transition).acquisition
      logterm(view(d.hazard,:,j),1)
    else
      logterm(view(origins.selected,:,j),1)
      # All possible origins with a positive coefficient must have the
      # same weight for the denominator to cancel. Check every basis
      # term, even when a parameter currently makes its rate zero.
      if origins.weighted !== nothing && !origins.cancels[j]
        logterm(view(d.hazard,:,j),1)
        logterm(view(origins.weighted,:,j),-1)
      end
    end
  end
  matrix = reshape(mixed,length(spec.powers),length(signs))
  return PreparedRates(vars, fixed, powers, counts, constant[], d.exposure, matrix, signs, d.backends)
end

function _rate_input(plan, p; allowzero=false)
  q = _project_rate(p, keys(plan.fixed))
  q === plan.fixed ||
    throw(ArgumentError("A feature parameter changed. Prepare rates again."))
  x = Float64[_checked_rate(getproperty(p,k)) for k in plan.variables]
  all(v -> 0.0 < v < Inf || (allowzero && iszero(v)), x) ||
    throw(DomainError(x, allowzero ? "Rates must be finite and nonnegative" :
                                    "Prepared parameters must be finite and positive"))
  return x
end

function _monomials(plan,x,degree=nothing)
  q = ones(length(plan.exposure))
  haszero = degree !== nothing && any(iszero,x)
  @inbounds for k in eachindex(q)
    # A positive factor outside a conditional block contributes a
    # constant. A zero multiplier removes the term altogether, even
    # when that term would mix powers of the selected parameters.
    if haszero && any(j -> iszero(x[j]) && plan.powers[j,k] > 0, eachindex(x))
      q[k] = 0.0
      continue
    end
    degree === nothing || degree[k] > 0 || continue
    # Pure log terms already contribute their powers through counts.
    # With no exposure and no mixed rate, the product is never used.
    # Computing it can overflow even for a term multiplied by zero.
    iszero(plan.exposure[k]) && all(iszero, view(plan.mixed,k,:)) && continue
    for j in eachindex(x)
      power = plan.powers[j,k]
      power == 0 && continue
      if degree === nothing
        _basis_value(x[j])
        q[k] *= power == 1 ? x[j] : x[j]^power
        _basis_value(q[k])
      else
        # For a conditional draw these are already factored coefficients
        # or ratios of rates. Check their actual products. A normalized
        # ratio can span twice the exponent range of its inputs.
        for _ in 1:power
          q[k] = _positive_product(q[k],x[j])
        end
      end
    end
  end
  degree === nothing && !all(v -> 0 < v < Inf, q) && throw(_UnstableRates())
  return q
end

function _profile_density(plan, p, gradient)
  x = _rate_input(plan, p)
  q = _monomials(plan,x)
  g = gradient ? Float64.(plan.counts) : nothing
  value = plan.constant
  @inbounds for j in eachindex(x)
    value += plan.counts[j]*log(x[j])
  end
  @inbounds for k in eachindex(q)
    cost = _positive_product(q[k],plan.exposure[k])
    value -= cost
    if gradient
      for i in eachindex(x)
        g[i] -= plan.powers[i,k]*cost
      end
    end
  end
  @inbounds for j in eachindex(plan.signs)
    hazard = 0.0
    for k in eachindex(q)
      hazard += _positive_product(q[k], plan.mixed[k,j])
    end
    0.0 < hazard < Inf || throw(_UnstableRates())
    value += plan.signs[j]*log(hazard)
    if gradient
      for k in eachindex(q)
        part = plan.signs[j] * (q[k] * plan.mixed[k,j] / hazard)
        for i in eachindex(x)
          g[i] += plan.powers[i,k]*part
        end
      end
    end
  end
  gradient || return value
  g ./= x
  all(isfinite, g) || throw(_UnstableRates())
  return (value=value, gradient=NamedTuple{plan.variables}(Tuple(g)))
end

(plan::PreparedRates)(p) = _profile_density(plan, p, false)

"""
    rate_gradient(plan, parameters)

Return the log density from [`prepare_rates`](@ref) and its derivatives
with respect to the named formula parameters, on their original scale.
Inputs used only by local coefficients stay fixed. Observation, genetic
and parameter-prior terms are separate.
"""
rate_gradient(plan::PreparedRates, p) = _profile_density(plan, p, true)

function _fixed_rate_inputs(spec,p)
  q = _project_rate(p,spec.inputs)
  isbits(q) || throw(ArgumentError("Feature parameters must be immutable scalar values"))
  return q
end

# Dense Float64 matrices can use BLAS. Factorized rates may be pooled.
# For local callbacks and sparse support an interval pass avoids building
# the reverse index and updating every susceptible exit after each jump.
_interval_candidate(r) = r isa SourceRates && !(r.pair isa FactorizedRates) &&
                         (r.candidates !== nothing || !(r.pair isa Matrix{Float64}))

function _interval_basis(models,h)
  length(h.initial) >= 32 && !isempty(models) || return nothing
  first_model = first(models)
  isempty(first_model.changes) || return nothing
  any(m -> any(_interval_candidate,values(m.rates)),models) || return nothing
  roles = _one_pass_edges(h.graph)
  roles === nothing && return nothing
  if first_model.conditioning === :first_event
    all(==(roles.acquisition.from),h.initial) || return nothing
  end
  path = _case_intervals(h,roles)
  return path === nothing ? nothing : (;roles,path)
end

function _prepare_statistics(models, h, p, backend=:auto, blocksize=192, maxbytes=64*1024^2)
  d = _RateStatistics(length(models), length(h.events))
  n = length(h.initial)
  # For short paths the two initial matrix products can dominate. Try
  # batching only when there are enough events to amortize that work.
  batch = backend === :auto && n >= 256 && length(h.events) >= cld(n,4)
  intervals = backend === :auto ? _interval_basis(models,h) : nothing
  for b in eachindex(models)
    if intervals !== nothing && any(_interval_candidate,values(models[b].rates))
      _case_statistics!(d,b,models[b],h,p,intervals.roles,intervals.path)
      continue
    end
    if batch && any(r -> r isa SourceRates,values(models[b].rates))
      _static_rates!(d,b,models[b],h,:blocks,blocksize,maxbytes) && continue
      # A correction can lose precision partway through a block. The
      # single-event calculation starts with a completely clean row.
      d.first[b] = d.exposure[b] = 0.0
      fill!(view(d.hazard,b,:),0.0)
    end
    if backend !== :table && _static_rates!(d,b,models[b],h,backend,blocksize,maxbytes)
      continue
    end
    # A static pass can stop at a dominant source departure or when the
    # requested workspace is too small. Discard all of its partial rows.
    d.first[b] = 0.0
    _record_rates!(d,b,models[b],h,p)
  end
  return d
end

"""
    prepare_rates(model, history, parameters=NamedTuple(); sources=nothing,
                  backend=:auto, blocksize=192, maxbytes=64*1024^2)

Prepare the epidemic log density on one history. Evaluate the result as
`plan(p)` at many positive values of the named [`RateFormula`](@ref)
parameters. With `sources` include the conditional assignment probability,
including any normalized network prior. Without links a TNILM integrates
them out. Supply links for PhyloILM. Add any genetic, observation and
parameter-prior terms separately. [`logtarget`](@ref) computes the full target.

Use `backend=:table` for the general event table. The default `:auto`
uses durations for static individual rates. For one-pass courses with
distinct dates and no rate changes it can integrate local or sparse pair
rates directly over each shared interval at risk (`:intervals`). This
requires fixed follow-up or entirely susceptible entry. For static dense
Float64 matrices it tries `:blocks` when there are at least 256 people and one
event per four people. This heuristic can be overridden. A zero diagonal
allows matrix products followed by exact corrections within blocks of up
to `blocksize` events. No event time is rounded. Otherwise `:auto` tries
`:events`, which updates pressure at each jump. `maxbytes` limits extra
dense layout or batch buffers. The general event table handles unsupported
terms or unsafe cancellation. Inspect `plan.backends` for the calculation
used for each monomial.

Use constants, stored vectors or matrices, factored rates or declared
local coefficients. Parameters read by a coefficient must be distinct
from formula parameters. Pass their values at preparation and evaluation.
For numerical safety use `logtarget` for extreme coefficient or
monomial scales outside `2.0^-144` to `2.0^144`. Zero coefficients are valid.
The plan is a snapshot. Rebuild after changing data, history, sources,
the network prior or coefficient inputs. The full calculation also allows
zero parameter values and general Julia callbacks.
"""
function prepare_rates(m::EpidemicModel{M}, h::History, p=NamedTuple();
                       sources=nothing, backend::Symbol=:auto, blocksize::Integer=192,
                       maxbytes::Integer=64*1024^2) where M
  backend in (:auto,:table,:events,:blocks) ||
    throw(ArgumentError("Use :auto, :table, :events or :blocks"))
  blocksize > 0 && maxbytes >= 0 || throw(ArgumentError("Invalid blocksize or memory limit"))
  _check_history(m,h)
  if h.ties !== :reject && m.conditioning !== :first_event &&
     any(k -> h.events[k].time == h.events[k-1].time, 2:length(h.events))
    throw(ArgumentError("Fixed follow-up requires distinct times"))
  end
  M === ILM && sources !== nothing && throw(ArgumentError("Sources require TNILM or PhyloILM"))
  M === PhyloILM && sources === nothing && throw(ArgumentError("PhyloILM requires episode links"))
  spec = _rate_basis(m)
  spec === nothing && throw(ArgumentError(
    "Use at most 64 monomials and declare feature inputs separately from formula parameters"))
  fixed = _fixed_rate_inputs(spec,p)
  cached = _with_rate_cache(m)
  models = [_basis_model(cached, power) for power in spec.powers]
  d = _prepare_statistics(models,h,p,backend,blocksize,maxbytes)
  origins = _source_rows(m,h,p,models,sources)
  return _compile_rates(m,h,spec,fixed,d,origins)
end
