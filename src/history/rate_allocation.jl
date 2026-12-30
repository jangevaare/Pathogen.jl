"""
    RateAllocation(; passes=2, walk_scale=nothing)

Update the parameters of an additive [`RateFormula`](@ref) on a complete
case roster. Each jump is temporarily assigned to a term with probability
proportional to its hazard. Given those assignments the linear rates have
independent Gamma or upper-truncated Gamma conditionals.

Each of the `passes` allocation steps proposes a change to one additional
declared coefficient input, if present (for example a distance exponent).
Its Metropolis ratio integrates out the linear rates. Redraw those rates
even on rejection, then use the updated parameters in the next pass.
The same exposure table remains valid until a coefficient input changes.
The auxiliary term labels are discarded. Retained transmission links are
drawn from the updated total hazards.

With one additional input the pilot can adjust the width of its
symmetric random walk after warmup. A ranked plan uses the same fixed
width in the comparison and production. Set `walk_scale` to a positive
multiplier to override this adjustment. The starting width is 2.38 times the prior
standard deviation divided by the square root of the acquisition count
(or one for no acquisitions). Independent prior draws keep their original
distribution.

Requires the assumptions of [`CaseTimeSweep`](@ref), independent Gamma or
Uniform(0, upper) priors for all linear rates, and at most one rate factor
per term. A coefficient input cannot also be a linear rate. Under
first-event conditioning the initial total hazard must have a single
term, so that its rate cancels from the first jump. The exposures and
jump hazards for the unscaled coefficients must be representable as
finite numbers. Rescale extreme units before fitting.
"""
struct RateAllocation
  passes::Int
  walk_scale::Union{Nothing,Float64}
  function RateAllocation(;passes=2,walk_scale=nothing)
    if walk_scale !== nothing
      walk_scale isa Real && !(walk_scale isa Bool) && 0 < Float64(walk_scale) < Inf ||
        throw(ArgumentError("walk_scale must be a positive finite multiplier"))
    end
    return new(_check_count(:passes,passes,1),walk_scale)
  end
end
_move_kind(::RateAllocation,problem) = :sweep
function _move_name(m::RateAllocation)
  extra = m.walk_scale === nothing ? "" : ", walk_scale=$(m.walk_scale)"
  return "RateAllocation(passes=$(m.passes)$extra)"
end

# For a scalar normal target of standard deviation s and Gaussian step
# of width w the acceptance probability is 2atan(2s/w)/π. Use that
# relationship as a guide, allowing at most a factor of two per pilot.
# Keep the starting scale when the observed rate is close to the target
# (within two worst-case binomial standard errors) or the pilot is short.
function _freeze_allocation(move,index,chains)
  move.walk_scale === nothing || return move
  label = string(index," ",_move_name(move))
  n = accepted = 0
  for chain in chains
    stats = get(chain.stats,label,nothing)
    stats === nothing && continue
    n += stats.walk_attempts
    accepted += stats.walk_accepted
  end
  n >= 32 || return move
  rate = accepted/n
  abs(rate - 2 * atan(2/2.38)/π) <= inv(sqrt(n)) && return move
  factor = rate == 1 ? 2.0 : clamp((2.38/2)*tanpi(rate/2),0.5,2.0)
  return RateAllocation(;passes=move.passes,walk_scale=factor)
end

function _allocation_basis(problem)
  _case_exclusion(problem) === nothing || return nothing
  m,priors = problem.model,problem.priors
  spec = _rate_basis(m)
  spec === nothing && return nothing
  isempty(spec.variables) && return nothing
  all(t -> length(t) <= 1,spec.powers) || return nothing
  # Reserve the usual range for prepared rates. With priors that place
  # appreciable mass outside it, leave the general rate updates in charge.
  for k in spec.variables
    haskey(priors,k) || return nothing
    prior = priors[k]
    if prior isa Gamma
      cdf(prior,2.0^-144) < eps() && ccdf(prior,2.0^144) < eps() || return nothing
    elseif prior isa Uniform
      minimum(prior) == 0 && 2.0^-80 <= maximum(prior) <= 2.0^144 || return nothing
    else
      return nothing
    end
  end
  inputs = Tuple(k for k in keys(priors) if !(k in spec.variables))
  try
    all(k -> k in spec.inputs && priors[k] isa ContinuousUnivariateDistribution &&
             0 < std(priors[k]) < Inf,inputs) || return nothing
  catch err
    err isa MethodError || rethrow()
    return nothing
  end
  if m.conditioning === :first_event
    roles = _one_pass_edges(m.graph)
    external = getproperty(m.rates,roles.acquisition.name).external
    external isa RateFormula && length(external.terms) > 1 && return nothing
  end
  return merge(spec,(;inputs))
end

# Resolve the basis once per block of sweeps. No user callback is evaluated
# in planning, and no parameter-dependent values are stored in a schedule.
function _allocation_setup(problem)
  spec = _allocation_basis(problem)
  spec === nothing && throw(ArgumentError(
    "RateAllocation requires complete cases, declared additive rates and Gamma or bounded uniform priors."))
  models = [_basis_model(problem.model,row,identity) for row in spec.powers]
  rows = map(k -> findfirst(==((k,)),spec.powers),spec.variables)
  # A feature proposal changes exactly one input. A basis row with no
  # dependency on that input retains every exposure and jump. A product
  # lowered to an opaque callback conservatively depends on all inputs.
  dependencies = map(models) do m
    row = _rate_basis(m)
    row === nothing ? spec.inputs : row.inputs
  end
  roles = _one_pass_edges(problem.model.graph)
  priors = map(k -> problem.priors[k],spec.variables)
  return (;spec,models,rows,dependencies,roles,priors)
end

function _level_storage(setup)
  isempty(setup.spec.inputs) && return nothing
  first_model = first(setup.models)
  n = length(first_model.initial)
  # Bound additional scratch to 8 MiB per chain. Avoid summing durations
  # if even the unweighted time at a level could overflow.
  64 <= n <= 1024 || return nothing
  a,b = first_model.window
  b-a <= floatmax(Float64)/(2n*n) || return nothing
  # Each pair can occur at a jump in at most one direction.
  links = n*(n-1)÷2
  free = 8*1024^2
  storage = Union{Nothing,_LevelExposure}[nothing for _ in setup.models]
  for (k,m) in enumerate(setup.models)
    r = getproperty(m.rates,setup.roles.acquisition.name)
    r isa SourceRates && r.pair isa LocalRate{<:_DeclaredRate{<:_PairLevels}} || continue
    r.pair.f.cache isa _LevelCache && _static_individuals(m) || continue
    any(in(setup.spec.inputs),setup.dependencies[k]) || continue
    levels = length(r.pair.f.f.levels)
    levels <= n*n÷4 || continue
    bytes = levels*sizeof(_RateSum) + links*sizeof(Int32) + (n+1)*sizeof(Int)
    bytes <= free || continue
    free -= bytes
    storage[k] = _LevelExposure(fill(_RateSum(),levels),Vector{Int32}(undef,links),zeros(Int,n+1))
  end
  return all(isnothing,storage) ? nothing : storage
end

# Scratch belongs to a prepared move on one chain. Alternate between
# two tables so rejecting a feature proposal never overwrites its baseline.
function _allocation_scratch(setup,n)
  rows = length(setup.models)
  current = _RateStatistics(rows,n)
  trial = isempty(setup.spec.inputs) ? nothing : _RateStatistics(rows,n)
  levels = _level_storage(setup)
  return (;current,trial,levels,labels=zeros(Int,n),counts=zeros(Int,rows),scale=ones(rows))
end

_same_inputs(inputs,changed) = changed === nothing ? isempty(inputs) : !(changed in inputs)

# A finite score for the scaled rates does not imply that an individual
# exposure is representable before scaling. Reject unsafe arithmetic
# before it can enter a conditional draw or a feature acceptance ratio.
function _check_allocation(d)
  for values in (d.first,d.exposure,d.hazard)
    all(x -> 0 <= x < Inf,values) || throw(_UnstableRates())
  end
  return d
end

function _allocation_statistics(setup,h,p,path=_case_intervals(h,setup.roles),previous=nothing,
                                scratch=nothing,changed=nothing)
  path === nothing && return _check_allocation(_prepare_statistics(setup.models,h,p))
  if scratch === nothing
    d = _RateStatistics(length(setup.models),length(h))
  else
    d = previous === scratch.current ? scratch.trial : scratch.current
    fill!(d.first,0.)
    fill!(d.exposure,0.)
    fill!(d.hazard,0.)
    fill!(d.backends,:table)
  end
  for (b,m) in enumerate(setup.models)
    if previous !== nothing && _same_inputs(setup.dependencies[b],changed)
      d.first[b] = previous.first[b]
      d.exposure[b] = previous.exposure[b]
      d.hazard[b,:] .= view(previous.hazard,b,:)
      d.backends[b] = previous.backends[b]
    else
      _case_statistics!(d,b,m,h,p,setup.roles,path)
    end
  end
  return _check_allocation(d)
end

function _prepare_move(mc,problem,move::RateAllocation,index)
  label = string(index," ",_move_name(move))
  stats = get!(() -> _MoveStats(:sweep),mc.stats,label)
  setup = _allocation_setup(problem)
  scratch = _allocation_scratch(setup,length(mc.current.history))
  return (;move,stats,block=nothing,setup,scratch)
end

# For a Uniform(0,u) prior put y = x/u. The integral over y in [0,1]
# is gamma(a)*P(a,z)/z^a, with a = count+1 and z = exposure*u.
# Below the shape, use the positive expansion about y=1. This also
# handles zero exposure and arbitrarily small truncation probabilities.
function _log_bounded_integral(a,z)
  if z >= a
    gamma = Gamma(a,1.)
    return logcdf(gamma,z) - a*log(z) - logpdf(gamma,1.) - 1
  end
  term = total = 1.0
  k = 0
  while term > eps(total)
    k += 1
    term *= z/(a+k)
    total += term
  end
  return log(total/a) - z
end

# Constants cancel between proposals because the allocation is fixed.
_allocation_mass(prior::Gamma,count,exposure) =
  -(count+first(Distributions.params(prior)))*log(exposure+inv(last(Distributions.params(prior))))
_allocation_mass(prior::Uniform,count,exposure) =
  _log_bounded_integral(count+1.,exposure*maximum(prior))
function _allocation_draw(rng,prior::Gamma,count,exposure)
  shape,scale = Distributions.params(prior)
  return rand(rng,Gamma(shape+count,inv(exposure+inv(scale))))
end
function _allocation_draw(rng,prior::Uniform,count,exposure)
  upper = maximum(prior)
  a,z = count+1.,exposure*upper
  # When truncation is severe, propose y with density proportional to
  # y^(a-z-1). The likelihood ratio relative to y=1 is at most one.
  if z < max(0.5*a,a-sqrt(a))
    while true
      logy = -randexp(rng)/(a-z)
      -randexp(rng) < z*(logy-expm1(logy)) && return upper*exp(logy)
    end
  end
  gamma = Gamma(a,inv(exposure))
  while true
    x = rand(rng,gamma)
    x <= upper && return x
  end
end

function _allocation_scale!(scale,setup,p)
  for (k,b) in zip(setup.spec.variables,setup.rows)
    scale[b] = p[k]
  end
  return scale
end

function _allocate_jumps!(rng,labels,counts,d,scale,first_event)
  fill!(counts,0)
  for j in eachindex(labels)
    total = 0.
    for b in eachindex(scale)
      total += scale[b]*d.hazard[b,j]
    end
    0 < total < Inf || throw(_UnstableRates())
    threshold = rand(rng)*total
    selected = 0
    for b in eachindex(scale)
      weight = scale[b]*d.hazard[b,j]
      weight > 0 || continue
      selected = b
      threshold -= weight
      threshold <= 0 && break
    end
    labels[j] = selected
    # At susceptible entry this jump has the same monomial as the
    # initial total. Its coefficient still enters the feature likelihood.
    first_event && j == 1 || (counts[selected] += 1)
  end
end

# Difference each log term before summing. In particular, a large
# fixed exposure must cancel without erasing the effect of a feature.
function _allocation_logratio(trial,d,problem,setup,scratch,h,p,q,changed)
  value = 0.0
  for (j,b) in enumerate(scratch.labels)
    trial.hazard[b,j] > 0 || return -Inf
    value += log(trial.hazard[b,j]) - log(d.hazard[b,j])
  end
  if problem.model.conditioning === :first_event
    total = sum(trial.first)
    total > 0 || return -Inf
    value += log(sum(d.first)) - log(total)
  end
  for (b,row) in enumerate(setup.spec.powers)
    if isempty(row)
      # Only the unscaled term enters the ratio as an absolute exposure.
      # Its rounded values can coincide even when the input has changed.
      if _wide_replay(d.exposure[b]) && !_same_inputs(setup.dependencies[b],changed)
        m = setup.models[b]
        value += Float64(_wide_case_exposure(m,h,p) - _wide_case_exposure(m,h,q))
      else
        value += d.exposure[b] - trial.exposure[b]
      end
    elseif trial.exposure[b] != d.exposure[b]
      prior = problem.priors[only(row)]
      count = scratch.counts[b]
      value += _allocation_mass(prior,count,trial.exposure[b]) -
               _allocation_mass(prior,count,d.exposure[b])
    end
  end
  return value
end

function _allocation_feature(rng,problem,h,setup,path,p,d,scratch,move,stats)
  k = rand(rng,setup.spec.inputs)
  prior = problem.priors[k]
  # A symmetric walk at the scale of a typical likelihood, mixed with
  # occasional independent prior draws to cross more distant modes.
  independent = rand(rng) < 0.1
  track = !independent && stats !== nothing && length(setup.spec.inputs) == 1
  track && (stats.walk_attempts += 1)
  width = 2.38*std(prior)/sqrt(max(1,count(_ -> true,acquisitions(h))))
  width *= something(move.walk_scale,1.0)
  x = independent ? rand(rng,prior) : p[k] + width*randn(rng)
  lp = _prior_logpdf(prior,x)
  isfinite(lp) || return p,d
  q = merge(p,NamedTuple{(k,)}((Float64(x),)))
  trial = _allocation_statistics(setup,h,q,path,d,scratch,k)
  ratio = _allocation_logratio(trial,d,problem,setup,scratch,h,p,q,k)
  independent || (ratio += lp - _prior_logpdf(prior,p[k]))
  log(rand(rng)) < ratio || return p,d
  track && (stats.walk_accepted += 1)
  return q,trial
end

function _allocation_start(setup,h,p,scratch=nothing,dates=_case_dates(h,setup.roles),incoming=nothing)
  if scratch === nothing || length(scratch.labels) != length(h)
    scratch = _allocation_scratch(setup,length(h))
  end
  path = _case_intervals(h,setup.roles,dates,incoming)
  if path !== nothing && scratch.levels !== nothing
    for (m,g) in zip(setup.models,scratch.levels)
      g === nothing && continue
      r = getproperty(m.rates,setup.roles.acquisition.name)
      _level_exposure!(g,m,h,setup.roles,path,r)
    end
    path = merge(path,(levels=scratch.levels,))
  end
  d = _allocation_statistics(setup,h,p,path,nothing,scratch)
  _allocation_scale!(scratch.scale,setup,p)
  return (;path,d,scratch)
end

function _allocation_score(work,problem,h,p,d,scale)
  score = try
    _linear_score(problem,h,p,d,scale)
  catch err
    # Keep the same draw if an unscaled coefficient loses precision.
    err isa _UnstableRates || rethrow()
    nothing
  end
  score === nothing && (score = _candidate(work,problem,h,p))
  score === nothing && throw(_UnstableRates())
  return score
end

function _allocate_rates(rng,move,problem,draw,work,setup,stats=nothing,
                         start=_allocation_start(setup,draw.history,draw.parameters))
  m,h,p = problem.model,draw.history,draw.parameters
  first_event = m.conditioning === :first_event
  spec = setup.spec
  (;path,d,scratch) = start
  (;labels,counts,scale) = scratch
  # The declared features cannot read a linear rate. Carry the linear
  # draws in row order until the last pass, then build the new parameters.
  for _ in 1:move.passes
    _allocate_jumps!(rng,labels,counts,d,scale,first_event)
    if !isempty(spec.inputs)
      p,d = _allocation_feature(rng,problem,h,setup,path,p,d,scratch,move,stats)
    end
    for (prior,b) in zip(setup.priors,setup.rows)
      rate = Float64(_allocation_draw(rng,prior,counts[b],d.exposure[b]))
      0 < rate < Inf || throw(_UnstableRates())
      scale[b] = rate
    end
  end
  values = map(b -> scale[b],setup.rows)
  p = merge(p,NamedTuple{spec.variables}(values))
  score = _allocation_score(work,problem,h,p,d,scale)
  return _accepted(work,_restore_sources(rng,m,h,p,score))
end

apply_move(rng,move::RateAllocation,problem,draw,work) =
  _allocate_rates(rng,move,problem,draw,work,_allocation_setup(problem))
function _apply_step(rng,move::RateAllocation,step,problem,old,work,interval,start=nothing)
  started = time_ns()
  if start === nothing
    start = _allocation_start(step.setup,old.history,old.parameters,step.scratch)
  end
  state = _allocate_rates(rng,move,problem,old,work,step.setup,step.stats,start)
  _count_move!(step.stats,work.outcome,_state_changed(old,state),started)
  return state
end

# In this schedule both moves score the same set of dates. Build one
# coefficient table, score the completed date pass with it, and reuse it
# as the baseline for allocation. Keep both source draws and move counters.
function _prepare_steps(mc,problem,moves::Tuple{CaseTimeSweep,RateAllocation})
  dates = _prepare_move(mc,problem,first(moves),1)
  rates = _prepare_move(mc,problem,last(moves),2)
  return ((;move=moves,block=nothing,dates,rates),)
end

function _apply_step(rng,moves::Tuple{CaseTimeSweep,RateAllocation},step,problem,old,work,interval)
  (;dates,rates) = step
  h,fixed,times,started = _sweep_dates(rng,dates.move,problem,old,work,dates.stats,dates.setup)
  _allowed_path(problem,h) || error("A case sweep produced a history outside support")
  p = old.parameters
  start = _allocation_start(rates.setup,h,p,rates.scratch,times,dates.setup.bounds.incoming)
  score = _allocation_score(work,problem,h,p,start.d,start.scratch.scale)
  state = _restore_sources(rng,fixed,h,p,score)
  dates.stats.nanoseconds += time_ns()-started
  return _apply_step(rng,rates.move,rates,problem,state,work,interval,start)
end
