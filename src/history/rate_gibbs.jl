"""
    RateGibbs(:recovery; condition_on_network=false)
    RateGibbs(:outside, :beta; condition_on_network=false)

Draw one rate or two competing rates from their exact conditional law.
Requires independent Gamma priors, [`RateFormula`](@ref) hazards linear
in the selected block, fixed observation parameters and no additional
parameter dependence. A jump must be independent of the block or have
a rate proportional to one selected rate or a sum of the two. Mixed
denominators, such as an initial competing hazard in a legacy fit, can
rule out this update. Use [`UpdateParameters`](@ref) for general models.

TNILM normally integrates out parents and restores them immediately.
Set `condition_on_network=true` to hold every parent fixed. This is
required for PhyloILM, together with a fixed substitution model. At an
acquisition with a common prior weight for all possible parents, the
weight cancels exactly. Unequal weights can leave a mixed denominator.
For a history too large for the automatic rate table budget, [`sampling_plan`](@ref)
selects a prior proposal for this block. An explicit Gibbs move raises an
error in this case.
"""
struct RateGibbs{T}
  block::T
  condition_on_network::Bool
  function RateGibbs(names::Symbol...; condition_on_network=false)
    1 <= length(names) <= 2 && allunique(names) ||
      throw(ArgumentError("Select one or two distinct rates"))
    return new{typeof(names)}(names,condition_on_network)
  end
end

"""
    RateScale(:outside, :beta, :recovery; condition_on_network=false)

Multiply a homogeneous block of rates by a common factor drawn from
its conditional Gamma distribution. All selected rates need independent
Gamma priors. Each affected log term, including a denominator, must
scale by a single power of the factor. Exposures must be linear.
The evidence and network requirements are those of [`RateGibbs`](@ref).
Combine this move with updates that change the ratios of the rates.
If a starting value in a multi-rate block is zero, the scale step
leaves the block alone until another update moves it into the interior.
"""
struct RateScale{T}
  block::T
  condition_on_network::Bool
  function RateScale(names::Symbol...; condition_on_network=false)
    !isempty(names) && allunique(names) || throw(ArgumentError("Select distinct rates"))
    return new{typeof(names)}(names,condition_on_network)
  end
end

_move_kind(move::Union{RateScale,RateGibbs}, problem) = :gibbs
function _move_name(move::Union{RateScale,RateGibbs})
  links = move.condition_on_network ? ", fixed parents" : ""
  return string(nameof(typeof(move)), "(", join(move.block,", "), links, ")")
end

_fixed_evidence(law) = false
_fixed_evidence(::Nothing) = true
_fixed_evidence(law::VisitSchedule) =
  law.sensitivity isa Real && law.specificity isa Real && law.missed isa Union{Real,AbstractVector{Bool}}
_fixed_evidence(law::DelayedReports) =
  law.detection isa Real && law.delay isa ContinuousUnivariateDistribution
_fixed_evidence(law::IndependentObservations) = all(_fixed_evidence,law.laws)

function _rate_conditions(problem, move)
  m = problem.model
  _fixed_evidence(problem.law) ||
    throw(ArgumentError("Use fixed visit and report parameters or UpdateParameters"))
  if m isa EpidemicModel{PhyloILM}
    move.condition_on_network && m.genetics.substitution isa NASM ||
      throw(ArgumentError("PhyloILM requires fixed parents and a fixed substitution model"))
  elseif m isa EpidemicModel{ILM} && move.condition_on_network
    throw(ArgumentError("ILM integrates out the parents"))
  end
  all(k -> haskey(problem.priors,k) && getproperty(problem.priors,k) isa Gamma, move.block) ||
    throw(ArgumentError("Give each selected rate an independent Gamma prior"))
end

function _rate_plan(work, problem, move, draw)
  _rate_conditions(problem,move)
  m = problem.model
  profile = _rate_profile(work,m,draw)
  if profile === nothing
    spec = _rate_basis(m)
    if spec !== nothing && !_profile_fits(spec,length(draw.history))
      throw(ArgumentError("The history exceeds the rate table budget. Use UpdateParameters or sampling_plan."))
    end
  end
  profile !== nothing && all(k -> k in profile.plan.variables,move.block) ||
    throw(ArgumentError("Declare the selected positive rates with RateFormula and list all feature inputs"))
  move.condition_on_network || return profile.plan
  origins = _source_rows(m,draw.history,draw.parameters,profile.models,draw.sources)
  return _compile_rates(m,draw.history,profile.basis,profile.plan.fixed,profile.statistics,origins)
end

function _scale_law(plan,p,priors,block)
  x = _rate_input(plan,p;allowzero=true)
  degree = zeros(Int,length(plan.exposure))
  a, r = 0.0, 0.0
  # In d dimensions the radial Jacobian is c^(d-1). Combined with
  # the priors this contributes c^(sum(shape) - 1) along a fixed ray.
  for name in block
    i = findfirst(==(name),plan.variables)
    shape, scale = Distributions.params(getproperty(priors,name))
    a += shape+plan.counts[i]
    r += x[i]/scale
    degree .+= view(plan.powers,i,:)
  end
  # Terms independent of the selected block cancel. A different rate
  # may have just moved far outside the scale of this conditional.
  q = _monomials(plan,x,degree)
  for k in eachindex(q)
    (plan.exposure[k] == 0 || q[k] == 0) && continue
    degree[k] <= 1 || throw(ArgumentError("The selected exposure is nonlinear"))
    degree[k] == 1 && (r += _positive_product(q[k],plan.exposure[k]))
  end
  for j in eachindex(plan.signs)
    power = -1
    for k in eachindex(degree)
      (plan.mixed[k,j] == 0 || q[k] == 0) && continue
      power < 0 && (power = degree[k])
      degree[k] == power || throw(ArgumentError("A log term mixes different powers of the scale"))
    end
    power >= 0 || throw(_UnstableRates())
    a += plan.signs[j]*power
  end
  0 < a < Inf && 0 < r < Inf || throw(_UnstableRates())
  isfinite(inv(r)) || throw(_UnstableRates())
  return Gamma(Float64(a),Float64(inv(r)))
end

# With posterior rates rx,ry the total S=rx*x+ry*y is independent
# of Z=ry*y/S. The inverse Jacobian S/(rx*ry) contributes one power
# of S. Each mixed rate contributes S times u*(1-Z)+v*Z.
struct _RatePair
  a::Float64
  b::Float64
  rx::Float64
  ry::Float64
  u::Vector{Float64}
  v::Vector{Float64}
end

function _pair_law(plan,p,priors,block)
  x, y = map(name -> findfirst(==(name),plan.variables), block)
  a0, sx = Distributions.params(getproperty(priors,block[1]))
  b0, sy = Distributions.params(getproperty(priors,block[2]))
  a, b = a0+plan.counts[x], b0+plan.counts[y]
  rx, ry = inv(sx), inv(sy)
  inputs = _rate_input(plan,p;allowzero=true)
  inputs[x] = inputs[y] = 1.0
  dx, dy = view(plan.powers,x,:), view(plan.powers,y,:)
  q = _monomials(plan,inputs,dx .+ dy)
  for k in eachindex(q)
    (q[k] == 0 || plan.exposure[k] == 0) && continue
    dx[k]+dy[k] <= 1 || throw(ArgumentError("The selected exposure is nonlinear"))
    e = _positive_product(plan.exposure[k],q[k])
    rx += dx[k]*e
    ry += dy[k]*e
  end
  u, v = Float64[], Float64[]
  for j in eachindex(plan.signs)
    f, g, c = 0.0, 0.0, 0.0
    for k in eachindex(q)
      w = _positive_product(plan.mixed[k,j],q[k])
      # A jump at a period boundary can contribute a rate with no exposure.
      w == 0 && continue
      dx[k]+dy[k] <= 1 || throw(ArgumentError("The selected hazard is nonlinear"))
      if dx[k] == 1
        f += w
      elseif dy[k] == 1
        g += w
      else
        c += w
      end
    end
    f == g == 0 && continue
    c == 0 || throw(ArgumentError("A hazard mixes the selected rates with another term"))
    if f == 0
      b += plan.signs[j]
    elseif g == 0
      a += plan.signs[j]
    else
      plan.signs[j] > 0 || throw(ArgumentError("A denominator depends on the rate share"))
      # Rescale the linear factor by a constant to keep the share stable.
      f /= rx
      g /= ry
      high = max(f,g)
      f /= high
      g /= high
      f > 0 && g > 0 || throw(_UnstableRates())
      push!(u,f)
      push!(v,g)
    end
  end
  all(t -> 0 < t < Inf, (a,b,rx,ry)) || throw(_UnstableRates())
  return _RatePair(a,b,rx,ry,u,v)
end

# Exact positive mixture for boundary modes and small event counts.
# After r mixed jumps, k of them have been allocated to the second
# rate. Integrating the next factor gives the rising Gamma ratios.
function _component_weights(d)
  n = length(d.u)
  logw = fill(-Inf,n+1)
  logw[1] = 0.0
  ax, by = log.(d.a .+ (0:n)), log.(d.b .+ (0:n))
  for r in 0:n-1
    f, g = log(d.u[r+1]), log(d.v[r+1])
    logw[r+2] = logw[r+1]+g+by[r+1]
    for k in r:-1:1
      a = logw[k+1]+f+ax[r-k+1]
      b = logw[k]+g+by[k]
      logw[k+1] = max(a,b)+log1p(exp(-abs(a-b)))
    end
    logw[1] += f+ax[r+1]
  end
  w = exp.(logw .- maximum(logw))
  return w ./ sum(w)
end

# For a positive linear factor f, the tangent to log(f) exceeds
# log(f) by q - log(1+q), where q is the fractional change in f.
# Accumulating these nonnegative gaps avoids subtracting two large
# log densities near a tangent or under a concentrated prior.
@inline function _log_gap(q, before, after)
  q < -0.5 && return q + (log(before)-log(after))
  abs(q) < 1.e-3 && return q*q*(0.5-q*(1/3-q*(0.25-q*(0.2-q/6))))
  return q-log1p(q)
end

function _share_gap(d,t,z,right=false)
  # z is measured from the nearer endpoint in a reflected piece.
  x,y = right ? (z,1-z) : (1-z,z)
  r = 1-t
  delta = right ? r-z : z-t
  gap = 0.0
  d.a > 1 && (gap += (d.a-1)*_log_gap(-delta/r,r,x))
  d.b > 1 && (gap += (d.b-1)*_log_gap(delta/t,t,y))
  for i in eachindex(d.u)
    u,v = d.u[i],d.v[i]
    base = r*u+t*v
    gap += _log_gap((v-u)*delta/base,base,x*u+y*v)
  end
  return gap
end
function _share_slope(d,z)
  r = 1-z
  slope = (d.b-1)/z-(d.a-1)/r
  precision = (d.b-1)/z^2+(d.a-1)/r^2
  for i in eachindex(d.u)
    w = (d.v[i]-d.u[i])/(r*d.u[i]+z*d.v[i])
    slope += w
    precision += w^2
  end
  return slope,precision
end
function _share_tangent(d,l,r,t,cut)
  slope = first(_share_slope(d,t))
  peak = slope > 0 ? r : l
  # Both pieces use the same reference height, the smooth log
  # density at the cut. Its absolute value cancels in their weights.
  height = _share_gap(d,t,cut)+slope*(peak-cut)
  return (l=l,r=r,at=t,slope=slope,peak=peak,height=height)
end

# A tangent anywhere on the log-concave share density gives an upper
# bound. The rough mode and curvature affect efficiency only.
function _share_envelope(d)
  d.a >= 1 && d.b >= 1 || return nothing
  lo, hi, z = 0.0, 1.0, 0.5
  for _ in 1:48
    slope, precision = _share_slope(d,z)
    iszero(precision) && break
    if abs(slope) < 0.03*sqrt(precision)
      h = inv(sqrt(precision))
      a, b = max(0.5*z,z-h), min(0.5*(1+z),z+h)
      0 < a < z < b < 1 || break
      left = _share_tangent(d,0.0,z,a,z)
      right = _share_tangent(d,z,1.0,b,z)
      return (left=left,right=right)
    end
    slope > 0 ? (lo = z) : (hi = z)
    next = z+slope/precision
    next = lo < next < hi ? next : (lo+hi)/2
    # If bisection rounds to an endpoint, keep the last interior
    # tangent. The bound is valid even when the mode is at 0 or 1.
    lo < next < hi || break
    z = next
  end
  # A mode may be on the boundary for an exponential prior. One
  # tangent at the best available point is also valid for a flat share.
  t = _share_tangent(d,0.0,1.0,z,z)
  return (left=t,right=t)
end

# A shape below one adds an integrable singularity at an endpoint.
# Split at one half and use distance z to the nearer endpoint. On each
# side the extra factor from the far endpoint is at most 2^(1-shape).
# In a narrow region at zero integrate z^(shape-1) exactly. Farther
# away its maximum on each [l,2l] is at most twice its minimum.
struct _ShareBound
  right::Bool
  l::Float64
  r::Float64
  slope::Float64
  power::Float64
  peak::Float64
  mass::Float64
  at::Float64
end

function _share_logaccept(d,t,z)
  gap = _share_gap(d,t.at,z,t.right)
  near, far = t.right ? (d.a,d.b) : (d.b,d.a)
  # The far singular factor is bounded at one half. For the near
  # factor use a power density on the first piece and a constant
  # upper bound at the left endpoint on subsequent pieces.
  far < 1 && (gap += (1-far)*log1p(1-2z))
  if t.power < 1
    gap += t.slope*(t.peak-z)
  elseif near < 1
    gap += (1-near)*(log(z)-log(t.l))
  end
  return -gap
end

function _bound_share!(out,t,d,right)
  l = right ? 1-t.r : t.l
  r = min(0.5,right ? 1-t.l : t.r)
  l < r || return
  slope = right ? -t.slope : t.slope
  peak = right ? 1-t.peak : t.peak
  near, far = right ? (d.a,d.b) : (d.b,d.a)
  power = min(near,1.0)
  height = t.height+max(1-far,0.0)*log(2.0)
  if l == 0 && power < 1
    b = min(r,inv(1+abs(slope)))
    top = slope > 0 ? b : l
    h = height+slope*(top-peak)
    mass = h+power*log(b)-log(power)
    push!(out,_ShareBound(right,0.0,b,slope,power,top,mass,t.at))
    l = b
  end
  while l < r
    b = power < 1 ? min(r,2*l) : r
    top = slope > 0 ? b : l
    h = height+slope*(top-peak)
    power < 1 && (h += (power-1)*log(l))
    mass = h+_time_logscale(slope,b-l)
    push!(out,_ShareBound(right,l,b,slope,1.0,top,mass,t.at))
    l = b
  end
end

function _share_bounds(d)
  smooth = _RatePair(max(1.0,d.a),max(1.0,d.b),d.rx,d.ry,d.u,d.v)
  env = _share_envelope(smooth)
  env === nothing && throw(_UnstableRates())
  bounds = _ShareBound[]
  for t in (env.left === env.right ? (env.left,) : (env.left,env.right))
    isfinite(t.height) && isfinite(t.slope) || throw(_UnstableRates())
    _bound_share!(bounds,t,d,false)
    _bound_share!(bounds,t,d,true)
  end
  return bounds
end

function _draw_pair(rng,d)
  n = length(d.u)
  if n < 32
    k = n == 0 ? 0 : sample(rng,0:n,Weights(_component_weights(d)))
    return (rand(rng,Gamma(d.a+n-k,inv(d.rx))),rand(rng,Gamma(d.b+k,inv(d.ry))))
  end
  bounds = _share_bounds(d)
  peak = maximum(t -> t.mass,bounds)
  weights = Weights([exp(t.mass-peak) for t in bounds])
  for _ in 1:2048
    t = sample(rng,bounds,weights)
    z = t.power == 1 ? _truncated_exponential_time(t.l,t.r,t.slope,rand(rng)) :
                       t.r * rand(rng)^(1/t.power)
    z === nothing && continue
    z > 0 || throw(_UnstableRates())
    diff = _share_logaccept(d,t,z)
    diff <= 1.e-9 || throw(_UnstableRates())
    if -randexp(rng) < diff
      s = rand(rng,Gamma(d.a+d.b+n,1.0))
      x, y = t.right ? (z,1-z) : (1-z,z)
      return (s*x/d.rx,s*y/d.ry)
    end
  end
  throw(_UnstableRates())
end

function apply_move(rng, move::Union{RateGibbs,RateScale}, problem, draw, work)
  plan = _rate_plan(work,problem,move,draw)
  block, p, m = move.block, draw.parameters, problem.model
  x = if move isa RateScale || length(block) == 1
    # Anchor the largest selected rate at one. A singleton then has its
    # ordinary Gamma conditional even when its current value is tiny.
    direction = if length(block) == 1
      (1.0,)
    else
      # A common multiplier has no way to leave a boundary face.
      any(k -> iszero(getproperty(p,k)),block) && return _infeasible(work,draw)
      high = maximum(k -> getproperty(p,k), block)
      parts = map(k -> getproperty(p,k)/high, block)
      all(>(0),parts) || throw(_UnstableRates())
      parts
    end
    unit = merge(p,NamedTuple{block}(direction))
    factor = rand(rng,_scale_law(plan,unit,problem.priors,block))
    map(x -> factor*x,direction)
  else
    _draw_pair(rng,_pair_law(plan,p,problem.priors,block))
  end
  all(y -> 0 < y < Inf, x) || throw(_UnstableRates())
  q = merge(p,NamedTuple{block}(x))
  score = _parameter_score(work,problem,draw,q)
  score === nothing && throw(_UnstableRates())
  if move.condition_on_network
    if m isa EpidemicModel{TNILM}
      score = _joint_score(m,draw.history,q,draw.sources,score)
    end
    isfinite(sum(score)) || throw(_UnstableRates())
    return _accepted(work,HistoryDraw(draw.history,q,draw.sources,score))
  end
  return _accepted(work,_parameter_state(rng,problem,draw,q,score))
end
