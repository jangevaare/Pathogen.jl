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
term, so that its rate cancels from the first jump.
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
  fixed = [all(r -> _declared_feature(r,false),values(m.rates)) for m in models]
  roles = _one_pass_edges(problem.model.graph)
  return (;spec,models,rows,fixed,roles)
end

# Dates and acquisition positions are shared by all the coefficient rows
# and all proposals within a rate move. Leave simultaneous events to the
# ordinary event table, which knows the requested within-time order.
function _allocation_dates(h,roles)
  positions = zeros(Int,individuals(h))
  for (k,e) in enumerate(h)
    k > 1 && h.events[k-1].time == e.time && return nothing
    e.transition === roles.acquisition.name && (positions[e.individual] = k)
  end
  return (;dates=_case_dates(h,roles),positions)
end

# A recipient and a potential source share at most one interval at risk.
# Evaluate a local pair rate once on that interval. The same rate enters
# the jump hazard if the source is still infectious at acquisition.
function _case_pressure!(d,b,m,h,p,roles,path,r::SourceRates)
  (;dates,positions) = path
  start,stop = _risk_interval(m,h)
  states = fill(roles.acquisition.from,individuals(h))
  exposure = _RateSum()
  for i in eachindex(states)
    t = dates.acquired[i]
    until = min(t,stop)
    until > start || continue
    hazard = _RateSum()
    for j in _candidates(r,i,states)
      j == i && continue
      left = max(start,dates.onset[j])
      right = min(until,dates.removed[j])
      right > left || continue
      states[j] = roles.onset.to
      rate = _pair_rate(r.pair,p,m.population,i,j,states,1)
      states[j] = roles.acquisition.from
      exposure = _add_rate(exposure,rate*(right-left))
      t == right && (hazard = _add_rate(hazard,rate))
    end
    isfinite(t) && (d.hazard[b,positions[i]] += _value(hazard))
  end
  # At conditioned entry the roster is entirely susceptible, so the
  # initial total has no pair component.
  d.exposure[b] += _value(exposure)
  d.backends[b] = :intervals
end

function _allocation_row!(d,b,m,h,p,roles,path)
  individual(r) = r isa SourceRates ? r.external : r
  if !all(r -> _static_coefficient(individual(r)),values(m.rates))
    return _record_rates!(d,b,m,h,p)
  end
  d.backends[b] = :durations
  for (edge,r) in zip(m.graph.transitions,values(m.rates))
    _durations!(d,b,m,h,edge,individual(r))
    r isa SourceRates && _case_pressure!(d,b,m,h,p,roles,path,r)
  end
end

function _allocation_statistics(setup,h,p,path=_allocation_dates(h,setup.roles),previous=nothing)
  path === nothing && return _prepare_statistics(setup.models,h,p)
  d = _RateStatistics(length(setup.models),length(h))
  for (b,m) in enumerate(setup.models)
    if previous !== nothing && setup.fixed[b]
      d.first[b] = previous.first[b]
      d.exposure[b] = previous.exposure[b]
      d.hazard[b,:] .= view(previous.hazard,b,:)
      d.backends[b] = previous.backends[b]
    else
      _allocation_row!(d,b,m,h,p,setup.roles,path)
    end
  end
  return d
end

function _prepare_move(mc,problem,move::RateAllocation,index)
  label = string(index," ",_move_name(move))
  stats = get!(() -> _MoveStats(:sweep),mc.stats,label)
  return (move=move,stats=stats,block=nothing,setup=_allocation_setup(problem))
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

function _allocate_jumps!(rng,labels,counts,d,spec,p,first_event)
  scale = Float64[isempty(row) ? 1. : p[only(row)] for row in spec.powers]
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
function _allocation_logratio(trial,d,priors,spec,labels,counts,first_event)
  value = 0.0
  for (j,b) in enumerate(labels)
    trial.hazard[b,j] > 0 || return -Inf
    value += log(trial.hazard[b,j]) - log(d.hazard[b,j])
  end
  if first_event
    total = sum(trial.first)
    total > 0 || return -Inf
    value += log(sum(d.first)) - log(total)
  end
  for (b,row) in enumerate(spec.powers)
    trial.exposure[b] == d.exposure[b] && continue
    if isempty(row)
      value += d.exposure[b] - trial.exposure[b]
    else
      prior = priors[only(row)]
      value += _allocation_mass(prior,counts[b],trial.exposure[b]) -
               _allocation_mass(prior,counts[b],d.exposure[b])
    end
  end
  return value
end

function _allocation_feature(rng,problem,h,setup,path,p,d,labels,counts,first_event,move,stats)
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
  trial = _allocation_statistics(setup,h,q,path,d)
  ratio = _allocation_logratio(trial,d,problem.priors,setup.spec,labels,counts,first_event)
  independent || (ratio += lp - _prior_logpdf(prior,p[k]))
  log(rand(rng)) < ratio || return p,d
  track && (stats.walk_accepted += 1)
  return q,trial
end

function _allocate_rates(rng,move,problem,draw,work,setup,stats=nothing)
  m,h,p = problem.model,draw.history,draw.parameters
  first_event = m.conditioning === :first_event
  spec = setup.spec
  path = _allocation_dates(h,setup.roles)
  d = _allocation_statistics(setup,h,p,path)
  labels = zeros(Int,length(h))
  counts = zeros(Int,length(spec.powers))
  for _ in 1:move.passes
    _allocate_jumps!(rng,labels,counts,d,spec,p,first_event)
    if !isempty(spec.inputs)
      p,d = _allocation_feature(rng,problem,h,setup,path,p,d,labels,counts,first_event,move,stats)
    end
    values = map(spec.variables,setup.rows) do k,b
      _allocation_draw(rng,problem.priors[k],counts[b],d.exposure[b])
    end
    all(x -> 0 < x < Inf,values) || throw(_UnstableRates())
    p = merge(p,NamedTuple{spec.variables}(values))
  end
  score = try
    plan = _compile_rates(m,h,spec,_project_rate(p,spec.inputs),d,nothing)
    HistoryScore(plan(p),0.,0.,_parameter_prior(m,p,problem.priors),0.)
  catch err
    # A very long exposure can yield a positive draw outside the
    # conservative exponent range of a prepared polynomial. Keep the
    # same draw and evaluate it with the ordinary likelihood.
    err isa _UnstableRates || rethrow()
    _candidate(work,problem,h,p)
  end
  score !== nothing && isfinite(sum(score)) || throw(_UnstableRates())
  return _accepted(work,_restore_sources(rng,m,h,p,score))
end

apply_move(rng,move::RateAllocation,problem,draw,work) =
  _allocate_rates(rng,move,problem,draw,work,_allocation_setup(problem))
function _apply_step(rng,move::RateAllocation,step,problem,old,work,interval)
  started = time_ns()
  state = _allocate_rates(rng,move,problem,old,work,step.setup,step.stats)
  _count_move!(step.stats,work.outcome,_state_changed(old,state),started)
  return state
end
