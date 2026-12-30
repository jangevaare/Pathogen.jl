# Post-processing operates on acquisition episodes, never on the date
# someone becomes infectious or on the date a report arrives.
function _bin_edges(edges; equal=false)
  cuts = Float64[_time_key(Float64(t)) for t in edges]
  length(cuts) >= 2 && all(isfinite,cuts) && all(dt -> 0 < dt < Inf,diff(cuts)) ||
    throw(ArgumentError("Supply at least two strictly increasing finite bin edges"))
  if equal
    # Large calendar offsets can lose the last few bits of a width
    # computed by subtraction. Check the grid without changing dates.
    grid = range(first(cuts);stop=last(cuts),length=length(cuts))
    dt = step(grid)
    for i in 2:length(cuts)
      tol = min(dt/8, 2*max(eps(cuts[i-1]),eps(cuts[i])))
      isapprox(cuts[i]-cuts[i-1],dt;atol=tol,rtol=sqrt(eps(Float64))) ||
        throw(ArgumentError("Discrete lag weights require equal bin widths"))
    end
  end
  return cuts
end

function _check_followup(h,cuts,complete)
  if h.inferred_window
    complete || throw(ArgumentError("Confirm coverage of a one-pass case series with assume_complete=true"))
  elseif !(h.window[1] <= first(cuts) && last(cuts) <= h.window[2])
    throw(ArgumentError("Use bins inside the fixed follow-up interval"))
  end
end

# Drawn links are usually in acquisition order. Resolve arbitrary input
# order by ID only on a mismatch, without rearranging the caller's links.
function _acquisition_links(h,links)
  parents = sizehint!(Dict{EpisodeID,_Source}(),length(links))
  for item in links
    haskey(parents,item.child) && throw(ArgumentError("Duplicate child episode"))
    parents[item.child] = item.source
  end
  ordered = sizehint!(Transmission[],length(links))
  for e in acquisitions(h)
    child = EpisodeID(e.individual,e.id)
    haskey(parents,child) || throw(ArgumentError("Missing parent of $child"))
    push!(ordered,Transmission(child,parents[child]))
  end
  return ordered
end

function _ordered_parents(h,links)
  links isa AbstractVector{Transmission} ||
    throw(ArgumentError("Provide episode links or explicitly count all acquisitions as local"))
  ordered = firstindex(links) == 1 ? links : collect(links)
  states = copy(h.initial)
  active = zeros(Int,length(states))
  n = 0
  for e in h
    edge = transition(h.graph,e.transition)
    if edge.acquisition
      n += 1
      child = EpisodeID(e.individual,e.id)
      n <= length(links) || throw(ArgumentError("Missing parent of $child"))
      ordered[n].child === child || (ordered = _acquisition_links(h,links))
      src = ordered[n].source
      if src !== nothing
        j = src.individual
        1 <= j <= length(states) && active[j] == src.id && j != e.individual &&
          states[j] in h.graph.infectious || throw(ArgumentError("Ineligible source for $child"))
      end
      active[e.individual] = e.id
    end
    states[e.individual] = edge.to
  end
  n == length(links) || throw(ArgumentError("Unexpected child episode"))
  return ordered
end

_episode_parents(h,links) = Dict(item.child => item.source for item in _ordered_parents(h,links))

function _incidence(h,cuts,links,external,complete)
  _check_followup(h,cuts,complete)
  external in (:imported,:local) || throw(ArgumentError("Use external=:imported or :local"))
  parents = external === :imported ? _ordered_parents(h,links) : nothing
  n = length(cuts)-1
  local_cases, imports = zeros(Int,n), zeros(Int,n)
  imported = Bool[]
  times = Float64[]
  for (j,e) in enumerate(acquisitions(h))
    e.time > last(cuts) && break
    outside = parents !== nothing && parents[j].source === nothing
    push!(times,e.time)
    push!(imported,outside)
    k = searchsortedfirst(cuts,e.time)-1
    k > 0 || continue
    group = outside ? imports : local_cases
    group[k] += 1
  end
  return (cases=local_cases,imports=imports,times=times,imported=imported)
end

"""
    episode_incidence(history, edges; sources=nothing, external=:imported,
                      assume_complete=false)
    episode_incidence([rng,] simulation, edges; ...)

Count follow-up acquisitions, including repeat episodes, in `(left,right]`
bins. Entry infections have no dated acquisition. By default external
parents are counted separately as imports. This requires episode links.
Use `external=:local` only when all acquisitions should count as local.
For one-pass histories explicitly confirm coverage of the requested
interval with `assume_complete=true`. This cannot extend fixed follow-up,
including a supplied interval with the one-pass ordering of ties.
A conventional simulation with a
decomposition draws compatible sources when imports are requested.
"""
function episode_incidence(h::History,edges;sources=nothing,external=:imported,assume_complete=false)
  cuts = _bin_edges(edges)
  counts = _incidence(h,cuts,sources,external,assume_complete)
  return DataFrame(left=cuts[1:end-1],right=cuts[2:end],local_cases=counts.cases,
                   imported=counts.imports)
end

function _reproduction_history(rng,sim::Simulation{M},needlinks) where M
  h = sim.history
  h === nothing && throw(ArgumentError("Simulate a history first"))
  links = needlinks && M === ILM ? sample_sources(rng,sim.model,h,sim.parameters) : sim.sources
  return h,links
end

function episode_incidence(rng::AbstractRNG,sim::Simulation,edges;external=:imported,kwargs...)
  h,links = _reproduction_history(rng,sim,external === :imported)
  return episode_incidence(h,edges;sources=links,external=external,kwargs...)
end
episode_incidence(sim::Simulation,edges;kwargs...) =
  episode_incidence(_default_rng(),sim,edges;kwargs...)

struct _RenewalWindow
  cases::Int
  imports::Int
  pressure::Float64
  status::Symbol
end

function _renewal_windows(cases,imports,pressure,impossible,width,logtails=nothing)
  1 <= width <= length(cases) || throw(ArgumentError("Use a window length in bins within the series"))
  out = _RenewalWindow[]
  for t in width:length(cases)
    interval = t-width+1:t
    exposure = sum(view(pressure,interval))
    # A single local infection at zero modeled intensity gives the
    # entire window zero likelihood, even if other bins have pressure.
    infections = sum(view(cases,interval))
    # The sum of several subnormal masses can be representable even
    # if each bin would round to zero separately.
    extra = -Inf
    if logtails !== nothing
      for j in interval
        logtails[j] == -Inf || (extra = _report_logadd(extra,logtails[j]))
      end
      exposure += exp(extra)
    end
    tiny = isfinite(extra)
    status = any(view(impossible,interval)) ? :incompatible :
             isnan(exposure) ? :incomplete : exposure > 0 ? :ok :
             tiny ? :underflow : infections > 0 ? :incompatible : :prior_only
    push!(out,_RenewalWindow(infections,sum(view(imports,interval)),exposure,status))
  end
  return out
end

function _case_counts(x)
  total = 0
  for v in x
    v isa Integer && 0 <= v <= typemax(Int)-total ||
      throw(ArgumentError("Incidence must consist of nonnegative integer counts with a representable sum"))
    total += Int(v)
  end
  return Int[v for v in x]
end

function _lag_windows(cases,imports,weights,previous,width)
  length(imports) == length(cases) || throw(DimensionMismatch("Align local and imported counts"))
  w = Float64[]
  for value in weights
    value isa Real && value >= 0 ||
      throw(ArgumentError("Generation interval masses must be nonnegative"))
    mass = Float64(value)
    isfinite(mass) && (mass > 0 || iszero(value)) ||
      throw(ArgumentError("Use generation interval masses representable as Float64"))
    push!(w,mass)
  end
  isapprox(sum(w),1.0) ||
    throw(ArgumentError("Supply generation interval masses summing to one at lags 1, 2, …"))
  w ./= sum(w)
  history = _case_counts(previous)
  n = length(history)
  total = [Float64.(history);Float64.(cases) .+ imports]
  pressure = zeros(length(cases))
  impossible = falses(length(cases))
  for t in eachindex(cases)
    for lag in eachindex(w)
      iszero(w[lag]) && continue
      i = n+t-lag
      if i <= 0
        pressure[t] = NaN
        break
      end
      pressure[t] += w[lag]*total[i]
    end
    impossible[t] = cases[t] > 0 && iszero(pressure[t])
  end
  return _renewal_windows(cases,imports,pressure,impossible,width)
end

# An empty one-pass history has no observed time origin. Once the
# caller confirms coverage, use the first requested edge as entry.
_renewal_entry(h,cuts) = h.inferred_window && isempty(h.events) ? first(cuts) : h.window[1]

function _renewal_history(h,cuts,weights::AbstractVector,counts,prehistory,width)
  if prehistory === nothing
    # Use only fully covered earlier bins. Never add the entry prevalence
    # to the incident cases or impute zero incidence before observation.
    # Extend the calendar using the same spacing as a Julia range.
    # A tolerance on case times would move infections just after a
    # boundary into the previous bin.
    dt = step(range(first(cuts);stop=last(cuts),length=length(cuts)))
    previous = range(first(cuts);step=-dt,length=length(weights)+1)
    n = 0
    entry = _renewal_entry(h,cuts)
    while n < length(weights) && previous[n+2] >= entry
      previous[n+2] < previous[n+1] ||
        throw(ArgumentError("Earlier bin boundaries are indistinguishable. Supply prehistory."))
      n += 1
    end
    earlier = [_time_key(previous[j]) for j in n+1:-1:1]
    prehistory = zeros(Int,n)
    for u in counts.times
      u > first(cuts) && break
      k = searchsortedfirst(earlier,u)-1
      k > 0 && (prehistory[k] += 1)
    end
  end
  return _lag_windows(counts.cases,counts.imports,weights,prehistory,width)
end

# Continuous renewal intensity at t is R times sum(g(t-u), u<t).
# Integrating each kernel over the requested interval keeps exact dates
# and includes sources that acquired within that same interval.
function _renewal_logmass(g,lower,upper,u)
  left, right = lower-u, upper-u
  (left >= maximum(g) || right <= minimum(g)) && return -Inf
  right > left ||
    throw(ArgumentError("The calendar cannot distinguish these generation lags. Use wider bins."))
  mass = _report_interval_logmass(g,left,right)
  if mass == -Inf
    # A flat CDF can mean a gap in support or insufficient numerical
    # resolution. Never report zero pressure when the density is positive.
    a, b = max(left,minimum(g)), min(right,maximum(g))
    logpdf(g, a + (b-a)/2) > -Inf &&
      throw(ArgumentError("The generation distribution cannot resolve this interval. Try wider bins."))
  end
  return mass
end

function _renewal_logmass(g::Exponential,lower,upper,u)
  # Subtract the dates before translating to lags. Otherwise the
  # endpoints of a short interval can round to the very same lag.
  scale = mean(g)
  span = (upper-lower)/scale
  logmass = span == 0 ? log(upper-lower)-log(scale) : log(-expm1(-span))
  return logmass - (lower-u)/scale
end

function _renewal_history(h,cuts,g::ContinuousUnivariateDistribution,counts,prehistory,width)
  minimum(g) >= 0 || throw(ArgumentError("Generation intervals must be nonnegative"))
  entry = count(x -> x in h.graph.episode_states,h.initial)
  before = prehistory === nothing ? Float64[] : Float64[t for t in prehistory]
  last_lag = maximum(g)
  origin = _renewal_entry(h,cuts)
  first(cuts)-origin >= last_lag || length(before) >= entry ||
    throw(ArgumentError("Supply acquisition dates at or before entry for the initial episodes"))
  all(t -> isfinite(t) && t <= min(origin,first(cuts)),before) ||
    throw(ArgumentError("Prehistory dates must be finite and no later than entry"))
  allunique(counts.times) || throw(ArgumentError("Use binned lags for tied acquisition times"))
  times = [sort!(before);counts.times]
  n = length(cuts)-1
  pressure = zeros(n)
  impossible = falses(n)
  logtails = fill(-Inf,n)
  for t in 1:n
    lo, hi = cuts[t], cuts[t+1]
    # Finite support bounds how many early acquisitions matter.
    start = isfinite(last_lag) ? searchsortedfirst(times,lo-last_lag) : 1
    for j in start:length(times)
      u = times[j]
      u >= hi && break
      logmass = _renewal_logmass(g,max(u,lo),hi,u)
      mass = exp(logmass)
      0 <= mass <= 1 || throw(DomainError(mass,"Invalid generation interval mass"))
      if mass < floatmin(Float64) && isfinite(logmass)
        logtails[t] = _report_logadd(logtails[t],logmass)
      else
        pressure[t] += mass
      end
    end
  end
  for k in eachindex(counts.times)
    counts.imported[k] && continue
    u = counts.times[k]
    bin = searchsortedfirst(cuts,u)-1
    bin > 0 || continue
    supported = false
    for j in (length(before)+k-1):-1:1
      lag = u-times[j]
      lag > last_lag && break
      # A single endpoint of a continuous density carries no mass.
      # Use the left limit when a lag equals the start of support.
      lag <= minimum(g) && continue
      lp = logpdf(g,lag)
      (isnan(lp) || lp == Inf) && throw(ArgumentError("Use a finite generation density at observed lags"))
      if isfinite(lp)
        supported = true
        break
      end
    end
    supported || (impossible[bin] = true)
  end
  return _renewal_windows(counts.cases,counts.imports,pressure,impossible,width,logtails)
end

function _credible_tail(level)
  tail = (1-Float64(level))/2
  0 < tail < 0.5 && 1-tail < 1 ||
    throw(ArgumentError("Use a representable interval probability between zero and one"))
  return tail
end

function _renewal_prior(prior)
  prior isa Gamma || throw(ArgumentError("Use a Gamma prior in shape and scale form"))
  a,b = Distributions.params(prior)
  0 < Float64(a) < Inf && 0 < Float64(b) < Inf ||
    throw(ArgumentError("Use a finite positive Gamma shape and scale"))
  return Float64(a), Float64(b)
end

# Binned incidence can give many histories exactly the same Gamma law.
# Evaluate its tails once per trial value, then sum them in saved order
# to preserve both the draw weights and the rounding in a narrow gap.
function _rt_groups(laws)
  length(laws) < 16 && return nothing
  index = Dict{Tuple{Float64,Float64},Int}()
  distinct = eltype(laws)[]
  rows = Int[]
  for d in laws
    key = Distributions.params(d)
    j = get(index,key,0)
    if j == 0
      push!(distinct,d)
      j = length(distinct)
      index[key] = j
    end
    push!(rows,j)
    # Continuous dates often give distinct pressures in every draw.
    # Stop building the index if the first 128 laws all differ.
    length(rows) == length(distinct) == 128 && return nothing
  end
  length(distinct) == length(laws) && return nothing
  return (;distinct,rows,values=Vector{Tuple{Bool,Float64}}(undef,length(distinct)))
end

function _rt_probability(d,x)
  t = _rt_tail(d,x,false)
  return t > 0.5 ? (true,-_rt_tail(d,x,true)) : (false,t)
end

# A percentile can fall in the gap between two groups of histories.
# Keep small tails separate from whole units of probability so that
# 1 - a small tail cannot round to 1 before the comparison.
function _rt_residual(laws, p, x, groups)
  units = 0
  tails = _RateSum()
  if groups !== nothing
    for (i,d) in enumerate(groups.distinct)
      groups.values[i] = _rt_probability(d,x)
    end
  end
  for i in eachindex(laws)
    upper,t = groups === nothing ? _rt_probability(laws[i],x) : groups.values[groups.rows[i]]
    units += upper
    tails = _add_rate(tails,t)
  end
  gap = fma(p, Float64(length(laws)), -Float64(units))
  if gap == 0 && abs(_value(tails)) < floatmin(Float64)
    # Even the smaller tails can underflow. Compare their sums on a
    # log scale, counting each distribution on the same side as above.
    left = right = -Inf
    for d in laws
      if _rt_tail(d,x,false) > 0.5
        right = _report_logadd(right, _rt_logtail(d,x,true))
      else
        left = _report_logadd(left, _rt_logtail(d,x,false))
      end
    end
    # Only the sign is reliable at this scale.
    return left < right ? -floatmin(Float64) : floatmin(Float64)
  end
  return _value(tails) - gap
end

function _rt_tail(d, x, upper)
  # With a small shape the lower tail may be substantial even when
  # dividing x by the scale gives zero.
  if x/last(Distributions.params(d)) < floatmin(Float64)
    logF = _rt_logtail(d,x,false)
    return upper ? -expm1(logF) : exp(logF)
  end
  return upper ? ccdf(d,x) : cdf(d,x)
end

# Some versions of logccdf for Gamma throw for an extreme upper tail
# at large shape. Ask Rmath for the log probability directly.
function _rt_logtail(d, x, upper)
  a,scale = Distributions.params(d)
  if x/scale < floatmin(Float64)
    # When even x/scale underflows, the lower tail is (x/scale)^a
    # divided by Gamma(a+1), with a relative error at most x/scale.
    logF = a*(log(x)-log(scale)) + (1 + logpdf(Gamma(a+1,1.0),1.0))
    return upper ? log(-expm1(logF)) : logF
  end
  return Rmath.pgamma(x,a,scale,!upper,true)
end

function _rt_quantile(laws,p,groups=_rt_groups(laws))
  length(laws) == 1 && return quantile(first(laws),p)
  # Invert the average CDF. Averaging the component quantiles would
  # miss uncertainty in the underlying incidence and classifications.
  components = groups === nothing ? laws : groups.distinct
  lo,hi = 0.0,maximum(d -> quantile(d,p),components)
  residual(x) = _rt_residual(laws,p,x,groups)
  # A single component can overflow before the mixture's percentile.
  if isinf(hi)
    hi = floatmax(Float64)
    residual(hi) < 0 && return Inf
  end
  # Interpolate between successive evaluations only inside the bracket.
  # Bisect after two steps that cut the width by less than half. The
  # ends can be many orders of magnitude apart, even very close to zero.
  x = lo
  fx = -p * length(laws)
  trial = hi
  slow = 0
  while true
    mid = lo + (hi-lo)/2
    (mid == lo || mid == hi) && return mid
    previous, fprev = x, fx
    x = slow >= 2 || !(lo < trial < hi) ? mid : trial
    fx = residual(x)
    width = hi-lo
    if fx < 0
      lo = x
    else
      hi = x
    end
    slow = x == mid || hi-lo <= width/2 ? 0 : slow+1
    trial = fx == fprev ? NaN : x - (x-previous)*(fx/(fx-fprev))
    # Probe an adjacent float if the interpolant rounds to this endpoint.
    trial == x && (trial = fx < 0 ? nextfloat(x) : prevfloat(x))
  end
end

function _rt_frame(by_draw)
  values = Union{Float64,Missing}
  data = DataFrame(left=Float64[],right=Float64[],local_cases=Float64[],imported=Float64[],
                   pressure=values[],mle=values[],Rt=values[],sd=values[],lower=values[],upper=values[],
                   status=Symbol[],draws=Int[],incompatible=Int[],prior_only=Int[])
  if by_draw
    data[!,:chain] = Int[]
    data[!,:sweep] = Int[]
  end
  return data
end

function _renewal_law(a,b,w)
  # Preserve the prior scale when the data supply no information.
  # Use the rate form when exposure times scale would overflow.
  scale = b*w.pressure <= 1 ? b/(1+b*w.pressure) : inv(inv(b)+w.pressure)
  return Gamma(a+w.cases,scale)
end

function _rt_moments(laws,::Type{T}=Float64) where T
  n = length(laws)
  mu(d) = T(first(Distributions.params(d))) * last(Distributions.params(d))
  center = sum(d -> mu(d)/n,laws)
  # A component mean can overflow even with a representable SD.
  !isfinite(center) && T === Float64 && return _rt_moments(laws,BigFloat)
  sd = zero(T)
  for d in laws
    shape, scale = Distributions.params(d)
    sd = hypot(hypot(sd,sqrt(T(shape)/n)*scale),(mu(d)-center)/sqrt(T(n)))
  end
  return Float64(center),Float64(sd)
end

function _rt_row(left,right,windows,a,b,tail)
  n = length(windows)
  bad = count(w -> w.status === :incompatible,windows)
  prior_only = count(w -> w.status === :prior_only,windows)
  early = any(w -> w.status === :incomplete,windows)
  tiny = any(w -> w.status === :underflow,windows)
  status = bad > 0 ? :incompatible : early ? :incomplete : tiny ? :underflow :
           prior_only == n ? :prior_only : :ok
  cases = sum(w -> Float64(w.cases),windows)/n
  imports = sum(w -> Float64(w.imports),windows)/n
  pressure = sum(w -> w.pressure,windows)/n
  if bad > 0 || early || tiny
    return (left,right,cases,imports,(tiny || isnan(pressure)) ? missing : pressure,
            missing,missing,missing,missing,missing,status,n,bad,prior_only)
  end
  mle = prior_only > 0 ? missing : sum(w -> w.cases/w.pressure,windows)/n
  laws = [_renewal_law(a,b,w) for w in windows]
  center,sd = _rt_moments(laws)
  groups = _rt_groups(laws)
  return (left,right,cases,imports,pressure,mle,center,sd,_rt_quantile(laws,tail,groups),
          _rt_quantile(laws,1-tail,groups),status,n,bad,prior_only)
end

function _rt_table(windows,cuts,width,prior,level)
  a,b = _renewal_prior(prior)
  tail = _credible_tail(level)
  result = _rt_frame(false)
  for (i,window) in enumerate(windows)
    push!(result,_rt_row(cuts[i],cuts[i+width],(window,),a,b,tail))
  end
  return result
end

"""
    estimate_Rt(cases, weights; imported=zeros(Int,length(cases)), edges=0:length(cases),
                prehistory=Int[], window=1, prior=Gamma(1,5), level=0.95)
    estimate_Rt(history, edges, generation; sources=nothing, external=:imported, ...)
    estimate_Rt([rng,] simulation, edges, generation; ...)
    estimate_Rt([rng,] fit, edges, generation; burnin=1, thin=1, by_draw=false, ...)

Estimate the instantaneous reproduction number in successive windows
of `window` bins. Assume local incidence follows a Poisson renewal model
with a common reproduction number in each window. `cases` are local
acquisitions. Earlier local and imported acquisitions both contribute to
infectious pressure. The Gamma prior uses shape and **scale**. The result
gives the maximum likelihood estimate, posterior mean `Rt`, standard
deviation and equal-tail interval. Overlapping windows share observations.

The window calculation follows [Cori et al. (2013)](https://doi.org/10.1093/aje/kwt133).
For a worked example, see [If all you have are counts](@ref). With fitted
histories, Pathogen mixes the conditional posteriors over retained draws.

Use a vector of nonnegative lag probabilities summing to one, starting
at lag **one**. Each lag is one bin wide. `prehistory` gives total counts
before the first bin in chronological order. Without it, a dated history
uses fully observed earlier bins with the same spacing. Incomplete windows have
missing estimates. A local event at zero pressure is incompatible. With
no pressure and no cases, the posterior equals the prior. A continuous
exposure too small to represent yields `:underflow` and missing estimates.

On a dated history, give either these lag weights or a nonnegative
continuous generation interval distribution. The latter uses exact
acquisition times, including transmission within a bin. Its `prehistory`
is a vector of acquisition **times** before or at entry, required for
prevalent infections while their kernel could still contribute. For a
one-pass history with no jumps, the first requested edge is entry. Unlisted
pre-entry acquisitions are assumed absent. Specify the same time units as
the history. A lag exactly at the start of continuous support contributes
zero event intensity. Elsewhere the support check uses the density
at the observed lag, including at interior discontinuities. Use counts
if acquisition dates are rounded.

External acquisitions are counted as imports by default. This assumes
the external pressure represents introductions from outside the target
population. It can also represent unrecorded local sources, in which
case a different classification may be appropriate. A decomposable
ILM draws parents separately for each retained history. A total-only ILM
requires `external=:local` and a scientific reason to treat all cases as
local. Legacy fits require explicit `assume_complete=true` for the case
series. With a fit, the result is a two-stage mixture over histories and
parents. The column `mle` averages the per-draw maximum likelihood
estimates and is missing when any are unidentified. Use `by_draw=true`
for one row per window and retained draw. An incompatible
component leaves the combined estimate undefined. This calculation does
not update the underlying fit. See also [`cohort_reproduction`](@ref).
"""
function estimate_Rt(cases::AbstractVector,weights::AbstractVector;
                     imported=zeros(Int,length(cases)),edges=0:length(cases),
                     prehistory=Int[],window::Integer=1,prior=Gamma(1.,5.),level=0.95)
  cuts = _bin_edges(edges;equal=true)
  length(cuts) == length(cases)+1 || throw(DimensionMismatch("Expected one more edge than counts"))
  windows = _lag_windows(_case_counts(cases),_case_counts(imported),weights,prehistory,window)
  return _rt_table(windows,cuts,window,prior,level)
end

const _GenerationInterval = Union{AbstractVector,ContinuousUnivariateDistribution}

function estimate_Rt(h::History,edges,generation::_GenerationInterval;
                     sources=nothing,external=:imported,prehistory=nothing,
                     window::Integer=1,prior=Gamma(1.,5.),level=0.95,assume_complete=false)
  cuts = _bin_edges(edges;equal=generation isa AbstractVector)
  counts = _incidence(h,cuts,sources,external,assume_complete)
  windows = _renewal_history(h,cuts,generation,counts,prehistory,window)
  return _rt_table(windows,cuts,window,prior,level)
end

function estimate_Rt(rng::AbstractRNG,sim::Simulation,edges,generation;external=:imported,kwargs...)
  h,links = _reproduction_history(rng,sim,external === :imported)
  return estimate_Rt(h,edges,generation;sources=links,external=external,kwargs...)
end
estimate_Rt(sim::Simulation,edges,generation;kwargs...) =
  estimate_Rt(_default_rng(),sim,edges,generation;kwargs...)

function _reproduction_draws(visit,rng,fit::MCMC{M},needlinks,complete,burnin,thin) where M
  if !complete && fit.problem.model.conditioning === :first_event
    throw(ArgumentError("Confirm that the case series covers these bins with assume_complete=true"))
  end
  for (c,s,d) in _retained(fit,burnin,thin)
    h = d.history
    if h.inferred_window
      # A graph fit supplies its process interval even if start! was
      # given a matching conversion from a one-pass table.
      h = History(h.graph,h.initial,fit.problem.model.window,h.events;ties=h.ties)
    end
    links = needlinks && M === ILM ? sample_sources(rng,fit,d) : d.sources
    visit(c,s,h,links)
  end
end

function estimate_Rt(rng::AbstractRNG,fit::MCMC,edges,generation::_GenerationInterval;
                     external=:imported,prehistory=nothing,window::Integer=1,prior=Gamma(1.,5.),
                     level=0.95,assume_complete=false,burnin::Integer=1,thin::Integer=1,
                     by_draw::Bool=false)
  cuts = _bin_edges(edges;equal=generation isa AbstractVector)
  1 <= window < length(cuts) || throw(ArgumentError("Window length exceeds the series"))
  a,b = _renewal_prior(prior)
  tail = _credible_tail(level)
  result = _rt_frame(by_draw)
  samples = [_RenewalWindow[] for _ in 1:length(cuts)-window]
  _reproduction_draws(rng,fit,external === :imported,assume_complete,burnin,thin) do c,s,h,links
    counts = _incidence(h,cuts,links,external,assume_complete)
    windows = _renewal_history(h,cuts,generation,counts,prehistory,window)
    for (i,w) in enumerate(windows)
      if by_draw
        row = _rt_row(cuts[i],cuts[i+window],(w,),a,b,tail)
        push!(result,(row...,c,s))
      else
        push!(samples[i],w)
      end
    end
  end
  if !by_draw
    for i in eachindex(samples)
      push!(result,_rt_row(cuts[i],cuts[i+window],samples[i],a,b,tail))
    end
  end
  return result
end
estimate_Rt(fit::MCMC,edges,generation;kwargs...) =
  estimate_Rt(_default_rng(),fit,edges,generation;kwargs...)

struct _CohortCount
  episodes::Int
  offspring::Int
  active::Int
end

function _offspring(h,links,cuts,cutoff,complete)
  _check_followup(h,cuts,complete)
  last(cuts) <= cutoff < Inf && (h.inferred_window || cutoff <= h.window[2]) ||
    throw(ArgumentError("Follow each cohort through a common cutoff within follow-up"))
  parents = _ordered_parents(h,links)
  j = 0
  active = zeros(Int,length(h.initial))
  sizes = zeros(Int,length(cuts)-1)
  children = zeros(Int,length(sizes))
  for e in h
    e.time > cutoff && break
    i = e.individual
    tr = transition(h.graph,e.transition)
    if tr.acquisition
      j += 1
      parent = parents[j].source
      # Validation above guarantees that a parent is still in this
      # episode. Entry episodes and out-of-range cohorts have bin zero.
      if parent !== nothing
        bin = active[parent.individual]
        bin > 0 && (children[bin] += 1)
      end
      k = searchsortedfirst(cuts,e.time)-1
      active[i] = 0
      if 1 <= k <= length(sizes)
        sizes[k] += 1
        active[i] = k
      end
    end
    tr.to in h.graph.episode_states || (active[i] = 0)
  end
  unfinished = zeros(Int,length(sizes))
  for k in active
    k == 0 || (unfinished[k] += 1)
  end
  return [_CohortCount(sizes[j],children[j],unfinished[j]) for j in eachindex(sizes)]
end

function _offspring_frame(by_draw)
  data = DataFrame(left=Float64[],right=Float64[],cutoff=Float64[],episodes=Float64[],
                   offspring=Float64[],active_at_cutoff=Float64[],nonempty=Float64[],
                   realized_R=Union{Missing,Float64}[],lower=Union{Missing,Float64}[],
                   upper=Union{Missing,Float64}[],draws=Int[])
  if by_draw
    data[!,:chain] = Int[]
    data[!,:sweep] = Int[]
  end
  return data
end

function _cohort_row(l,r,cutoff,rows,tail)
  n = length(rows)
  sizes = sum(x -> x.episodes,rows)/n
  offspring = sum(x -> x.offspring,rows)/n
  active = sum(x -> x.active,rows)/n
  values = [x.offspring/x.episodes for x in rows if x.episodes > 0]
  if isempty(values)
    return (l,r,cutoff,sizes,offspring,active,0.,missing,missing,missing,n)
  end
  # Trim at most the requested mass from each empirical tail. With a
  # small number of occupied cohorts, interpolation could exclude every
  # observed value (for example when the only two ratios are 0 and 2).
  average = mean(values)
  skip = floor(Int,tail * length(values))
  sort!(values)
  return (l,r,cutoff,sizes,offspring,active,length(values)/n,average,
          values[1+skip],values[end-skip],n)
end

"""
    cohort_reproduction(history, links, edges; cutoff=last(history.window))
    cohort_reproduction([rng,] simulation, edges; ...)
    cohort_reproduction([rng,] fit, edges; burnin=1, thin=1, by_draw=false, ...)

Mean number of direct child acquisitions per episode acquired in each
`(left,right]` cohort. Include episodes with no children. Count children
through the cutoff, even after the cohort window ends. Entry episodes have
no known acquisition date and do not enter the denominator.

This is realized transmission through the cutoff. An episode still active
then may have future children. For a fit, `nonempty` reports the probability
of any episodes in the cohort. The mean and empirical equal-tail interval
of `realized_R` condition on a nonempty cohort. The limits are retained
ratios with at most half the excluded probability on either side.
Counts average over all draws.
For an ILM supply a decomposition so that the function can draw one set
of links per history. For one-pass fits confirm `assume_complete=true` and
supply a cutoff. See [`estimate_Rt`](@ref) for instantaneous transmission.
"""
function cohort_reproduction(h::History,links,edges;cutoff=last(h.window),
                             assume_complete=false,level=0.95)
  cuts = _bin_edges(edges)
  tail = _credible_tail(level)
  result = _offspring_frame(false)
  for (i,row) in enumerate(_offspring(h,links,cuts,cutoff,assume_complete))
    push!(result,_cohort_row(cuts[i],cuts[i+1],cutoff,(row,),tail))
  end
  return result
end

function cohort_reproduction(rng::AbstractRNG,sim::Simulation,edges;kwargs...)
  h,links = _reproduction_history(rng,sim,true)
  return cohort_reproduction(h,links,edges;kwargs...)
end
cohort_reproduction(sim::Simulation,edges;kwargs...) =
  cohort_reproduction(_default_rng(),sim,edges;kwargs...)

function cohort_reproduction(rng::AbstractRNG,fit::MCMC,edges;cutoff=_summary_end(fit),
                             assume_complete=false,level=0.95,burnin::Integer=1,
                             thin::Integer=1,by_draw::Bool=false)
  cuts = _bin_edges(edges)
  tail = _credible_tail(level)
  result = _offspring_frame(by_draw)
  samples = [_CohortCount[] for _ in 1:length(cuts)-1]
  _reproduction_draws(rng,fit,true,assume_complete,burnin,thin) do c,s,h,links
    for (i,w) in enumerate(_offspring(h,links,cuts,cutoff,assume_complete))
      if by_draw
        row = _cohort_row(cuts[i],cuts[i+1],cutoff,(w,),tail)
        push!(result,(row...,c,s))
      else
        push!(samples[i],w)
      end
    end
  end
  if !by_draw
    for i in eachindex(samples)
      push!(result,_cohort_row(cuts[i],cuts[i+1],cutoff,samples[i],tail))
    end
  end
  return result
end
cohort_reproduction(fit::MCMC,edges;kwargs...) =
  cohort_reproduction(_default_rng(),fit,edges;kwargs...)
