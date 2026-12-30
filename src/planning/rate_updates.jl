# Ignore a structural zero when testing whether all potential causes
# are linear in the block. Never infer zeros by probing the current path.
function _possible_powers!(powers,r)
  r isa Real && iszero(r) && return
  if r isa SourceRates
    _possible_powers!(powers,r.external)
    _possible_powers!(powers,r.pair)
  elseif r isa RateFormula
    for t in r.terms
      iszero(t.scale) || push!(powers,t.powers)
    end
  else
    _register_rate!(powers,Symbol[],r)
  end
end

# When the only unknowns in a rate are its linear multipliers, extra
# conditional draws reuse every exposure and jump. Count the jumps that
# could switch terms, without evaluating rates on a pilot or current path.
# With uncertain coefficients each pass can require a new pair traversal.
function _allocation_passes(problem,spec)
  isempty(spec.inputs) || return 2
  competing = 0
  for (name,rate) in pairs(problem.model.rates)
    powers = Tuple[]
    if rate isa SourceRates
      _has_pairs(rate.external) && _possible_powers!(powers,rate.external)
      _possible_parents(rate) && _possible_powers!(powers,rate.pair)
    else
      _possible_powers!(powers,rate)
    end
    length(unique!(powers)) > 1 || continue
    competing += count(w -> w.transition === name,problem.constraints.windows)
  end
  return clamp(competing,2,16)
end

function _linear_block(rows,block)
  affected = false
  for powers in rows
    isempty(powers) && continue
    degrees = [count(k -> k in block,row) for row in powers]
    all(iszero,degrees) && continue
    all(==(1),degrees) || return false
    affected = true
  end
  return affected
end

# Test the public model, independently of any one simulated path. Opaque
# or parameter-dependent features can still use manual rate updates.
_auto_rate(x) = false
_auto_rate(x::Real) = iszero(x) || 2.0^-144 <= x <= 2.0^144
_auto_rate(x::Union{Matrix,Vector}) = all(_auto_rate,x)
_auto_rate(x::SparseMatrixCSC) = all(_auto_rate,nonzeros(x))
_auto_rate(r::RateFormula) = all(t -> _auto_rate(t.scale) && _auto_rate(t.coefficient),r.terms)
_auto_rate(r::SourceRates) = _auto_rate(r.external) && _auto_rate(r.pair)
_auto_rate(r::FactorizedRates) = _auto_rate(r.recipient) && _auto_rate(r.source)

# Choose once from the model and the stated priors. Switching to another
# transition according to a proposal's numerical success can change the law.
function _direct_domain(problem,spec)
  for k in spec.variables
    haskey(problem.parameters,k) || return false
    x = getproperty(problem.parameters,k)
    x isa Real && iszero(x) && !haskey(problem.priors,k) && continue
    x isa Real && 2.0^-144 <= x <= 2.0^144 || return false
    if haskey(problem.priors,k)
      d = getproperty(problem.priors,k)
      d isa Gamma || return false
      # Conservative screening for diffuse or singular priors. The
      # bounds concern representability and never truncate a prior.
      cdf(d,2.0^-144) < eps(Float64) && ccdf(d,2.0^144) < eps(Float64) || return false
    end
  end
  return true
end

function _direct_blocks(problem,notes)
  m, priors = problem.model, problem.priors
  steps = ()
  m.conditioning === :fixed && _fixed_evidence(problem.law) || return steps
  genetic = m isa EpidemicModel{PhyloILM}
  if genetic && (!(m.genetics.substitution isa NASM) || m.tnprior !== nothing)
    return steps
  end
  isempty(priors) && return steps
  any(_has_formula,values(m.rates)) && all(_auto_rate,values(m.rates)) || return steps
  spec = _rate_basis(m)
  spec === nothing && return steps
  if !_direct_domain(problem,spec)
    push!(notes,"A prior or rate scale needs a general parameter update.")
    return steps
  end
  candidates = Symbol[k for k in keys(priors)
                      if k in spec.variables && getproperty(priors,k) isa Gamma]
  isempty(candidates) && return steps
  rows = map(values(m.rates)) do r
    powers = Tuple[]
    _possible_powers!(powers,r)
    # Fixed parameters cannot change between starts. A rate with a
    # prior might leave zero on its very first update.
    filter!(row -> !any(k -> !haskey(priors,k) && iszero(getproperty(problem.parameters,k)),row), powers)
    powers
  end
  # Check the whole model after removing structural zeros. A zero on
  # just the current history may disappear when a path is updated.
  all(group -> all(row -> length(row) <= 1,group),rows) || return steps
  for k in copy(candidates)
    if _linear_block(rows,(k,))
      steps = (steps...,RateGibbs(k;condition_on_network=genetic))
      filter!(!=(k),candidates)
    end
  end
  for k in copy(candidates)
    k in candidates || continue
    for other in candidates
      k === other && continue
      if _linear_block(rows,(k,other))
        steps = (steps...,RateGibbs(k,other;condition_on_network=genetic))
        filter!(v -> v !== k && v !== other,candidates)
        break
      end
    end
  end
  if length(candidates) > 2 && _linear_block(rows,candidates)
    steps = (steps...,RateScale(candidates...;condition_on_network=genetic))
    push!(notes,"A common scale changes all rates together. Separate proposals update their ratios.")
  end
  isempty(steps) || push!(notes,"The selected rate blocks have linear hazards and independent Gamma priors.")
  return steps
end

function _generic_update(priors,block)
  finite = try
    all(k -> 0 < var(getproperty(priors,k)) < Inf,block)
  catch err
    err isa MethodError || rethrow()
    false
  end
  return UpdateParameters(;block=block,covariance=finite ? :prior : nothing)
end

function _plan_parameters(problem,notes,risk_update)
  substitution = problem.substitution_parameters
  steps = risk_update === nothing ? _direct_blocks(problem,notes) : ()
  estimated = Symbol[]
  for move in steps
    move isa RateGibbs && append!(estimated,move.block)
  end
  keys_left = [k for k in keys(problem.priors) if !(k in estimated)]
  # A random walk almost surely misses a discrete support point. Keep the
  # original prior order within each block and leave point masses alone.
  discrete = Tuple(k for k in keys_left if problem.priors[k] isa DiscreteUnivariateDistribution &&
                   !_point_prior(problem.priors[k]) && (risk_update === nothing || k in substitution))
  isempty(discrete) || (steps = (steps..., UpdateParameters(; block=discrete)))
  remaining = filter(k -> !(k in discrete) && !_point_prior(problem.priors[k]), keys_left)
  sub = Tuple(k for k in remaining if k in substitution)
  risk = Tuple(k for k in remaining if !(k in substitution))
  isempty(sub) || (steps = (steps...,_generic_update(problem.priors,sub)))
  if risk_update !== nothing
    isempty(risk) && throw(ArgumentError("A risk update needs a nonsubstitution prior"))
    steps = (steps...,UpdateParameters(risk_update;block=risk))
  elseif !isempty(risk)
    steps = (steps...,_generic_update(problem.priors,risk))
  end
  return steps
end
