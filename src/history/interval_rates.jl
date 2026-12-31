# Local, time-independent rates on a one-pass course. Ordinary rate
# preparation, date sweeps and allocation all use these interval sums.
# Automatic preparation checks eligibility here. Both moves enforce the
# more restrictive complete-roster conditions in _case_exclusion.

# The course can be censored on either side. A date of -Inf means that
# the transition has already happened at entry, Inf that it never happens.
# SI and SIR share the same vector for acquisition and infectious onset.
struct _CaseDates
  acquired::Vector{Float64}
  onset::Vector{Float64}
  removed::Vector{Float64}
end

function _case_dates(h,roles)
  a = [s === roles.acquisition.from ? Inf : -Inf for s in h.initial]
  o = roles.acquisition === roles.onset ? a :
      [s === roles.onset.from || s === roles.acquisition.from ? Inf : -Inf for s in h.initial]
  r = [roles.removal !== nothing && s === roles.removal.to ? -Inf : Inf for s in h.initial]
  dates = _CaseDates(a,o,r)
  for e in h
    _case_vector(dates,roles,e)[e.individual] = e.time
  end
  return dates
end

_case_vector(d,roles,e) = e.transition === roles.acquisition.name ? d.acquired :
                          e.transition === roles.onset.name ? d.onset : d.removed

# A right-censored onset never contributes to a pair. Keep roster order
# when filtering a dense model and respect any more specific support.
function _case_sources(d,incoming=nothing)
  incoming === nothing || return incoming
  return all(t -> t < Inf,d.onset) ? eachindex(d.onset) : findall(t -> t < Inf,d.onset)
end

function _case_candidates(r,i,states,sources)
  r.candidates === nothing && _sparse_pairs(r.pair) === nothing || return _candidates(r,i,states)
  # Widen only the packed indices of a prepared sweep for local callbacks.
  return sources isa AbstractVector{<:AbstractVector} ? (Int(j) for j in sources[i]) : sources
end

const _DATE_RATE_ERROR = "Date updates need finite nonnegative pair rates"

# Both full date passes use the same dense layout. Allocate it only for
# those moves, once per chain. No retained history or link refers to it.
function _date_pairs!(work,n)
  pair = work.date_pairs
  if pair === nothing || size(pair) != (n,n)
    pair = work.date_pairs = Matrix{Float64}(undef,n,n)
  end
  return pair
end

_case_rates(m,p,d,roles,pair=Matrix{Float64}(undef,length(m.initial),length(m.initial));bounds=nothing) =
  _case_rates(m,p,d,roles,pair,getproperty(m.rates,roles.acquisition.name),bounds)
function _case_rates(m,p,d,roles,pair,rates::SourceRates,bounds)
  n = length(m.initial)
  pop = m.population
  # Only the two endpoints can be read by a local pair rate.
  states = fill(roles.onset.to,n)
  outside, progression, recovery = zeros(n), zeros(n), zeros(n)
  # Roster membership is fixed, but every rate may depend on parameters.
  fill!(pair,0.)
  listed = bounds === nothing ? nothing : bounds.incoming
  sources = _case_sources(d,listed)
  kernel = _bind_pair(rates.pair,p)
  for i in 1:n
    d.acquired[i] == -Inf && continue
    states[i] = roles.acquisition.from
    outside[i] = _individual_rate(rates.external,p,pop,i,states,1)
    latest = bounds === nothing ? Inf : bounds.latest[i]
    for j in _case_candidates(rates,i,states,sources)
      # Precomputed lists already exclude self, absent sources and
      # windows that can never overlap, even after a date changes.
      if listed === nothing
        (j == i || d.onset[j] == Inf || d.removed[j] == -Inf) && continue
        bounds !== nothing && bounds.earliest[j] >= latest && continue
      end
      rate = _pair_rate(kernel,p,pop,i,j,states,1)
      # A product of two finite factors can overflow even for a pair
      # that does not yet overlap. A zero duration would then give NaN.
      isfinite(rate) || throw(ArgumentError(_DATE_RATE_ERROR))
      pair[j,i] = rate
    end
    states[i] = roles.onset.to
  end
  if roles.acquisition !== roles.onset
    fill!(states,roles.onset.from)
    rate = getproperty(m.rates,roles.onset.name)
    for i in 1:n
      d.acquired[i] < Inf && d.onset[i] > -Inf &&
        (progression[i] = _individual_rate(rate,p,pop,i,states,1))
    end
  end
  if roles.removal !== nothing
    fill!(states,roles.removal.from)
    rate = getproperty(m.rates,roles.removal.name)
    for i in 1:n
      d.onset[i] < Inf && d.removed[i] > -Inf &&
        (recovery[i] = _individual_rate(rate,p,pop,i,states,1))
    end
  end
  return (;outside,progression,recovery,pair,first_event=m.conditioning === :first_event)
end

# Endpoint states and membership are fixed throughout this pass. Give
# ordinary replay and parent sampling the same table used by the date
# ratios, without evaluating every spatial callback a second time.
function _case_model(m,roles,table)
  names = keys(m.rates)
  rates = map(names) do name
    if name === roles.acquisition.name
      r = getproperty(m.rates,name)
      SourceRates(table.outside,table.pair;r.candidates)
    elseif name === roles.onset.name
      table.progression
    else
      table.recovery
    end
  end
  return _model_with(m;rates=NamedTuple{names}(rates))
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

# All coefficient rows and proposals within a rate move use the same
# dates and acquisition positions. Leave simultaneous events to the
# ordinary event table, which knows the requested within-time order.
function _case_intervals(h,roles,dates=_case_dates(h,roles),incoming=nothing)
  positions = zeros(Int,individuals(h))
  for (k,e) in enumerate(h)
    k > 1 && h.events[k-1].time == e.time && return nothing
    e.transition === roles.acquisition.name && (positions[e.individual] = k)
  end
  return (;dates,positions,sources=_case_sources(dates,incoming))
end

@inline function _case_overlap(dates,roles,j,start,until)
  onset = dates.onset[j]
  onset < until || return nothing
  left = onset > start ? onset : start
  right = until
  if roles.removal !== nothing
    removed = dates.removed[j]
    right = removed < until ? removed : until
    right > left || return nothing
  end
  return (left,right)
end

# A recipient and a potential source share at most one interval at risk.
# Evaluate a local pair rate once on that interval. The same rate enters
# the jump hazard if the source is still infectious at acquisition.
function _case_pressure!(d,b,m,h,p,roles,path,r::SourceRates)
  (;dates,positions) = path
  start,stop = _risk_interval(m,h)
  states = fill(roles.onset.to,individuals(h))
  exposure = _RateSum()
  kernel = _bind_pair(r.pair,p)
  for i in eachindex(states)
    t = dates.acquired[i]
    until = min(t,stop)
    until > start || continue
    states[i] = roles.acquisition.from
    hazard = _RateSum()
    for j in _case_candidates(r,i,states,path.sources)
      j == i && continue
      span = _case_overlap(dates,roles,j,start,until)
      span === nothing && continue
      left,right = span
      rate = _pair_rate(kernel,p,m.population,i,j,states,1)
      exposure = _add_rate(exposure,rate*(right-left))
      t == right && (hazard = _add_rate(hazard,rate))
    end
    states[i] = roles.onset.to
    isfinite(t) && (d.hazard[b,positions[i]] += _value(hazard))
  end
  # At conditioned entry the roster is entirely susceptible, so the
  # initial total has no pair component.
  d.exposure[b] += _value(exposure)
  d.backends[b] = :intervals
end

# For repeated pair covariates, a walk changes the weights but leaves
# the time spent at each value and the sources present at each jump
# unchanged. Record the latter in candidate order for stable addition.
struct _LevelExposure
  time::Vector{_RateSum}
  sources::Vector{Int32}
  ends::Vector{Int}
end

function _level_exposure!(g,m,h,roles,path,r)
  (;dates,positions) = path
  levels = r.pair.f.f.indices
  fill!(g.time,_RateSum())
  k = 0
  start,stop = _risk_interval(m,h)
  for i in eachindex(positions)
    t = dates.acquired[i]
    until = min(t,stop)
    if until > start
      for j in _case_candidates(r,i,m.initial,path.sources)
        j == i && continue
        span = _case_overlap(dates,roles,j,start,until)
        span === nothing && continue
        left,right = span
        slot = levels[j,i]
        g.time[slot] = _add_rate(g.time[slot],right-left)
        if t == right
          k += 1
          g.sources[k] = slot
        end
      end
    end
    g.ends[i+1] = k
  end
end

# Same compensated sum as _add_rate. Select the operands before computing
# the residual to keep the running hazard free of data-dependent branches.
@inline function _add_level_rate(a::_RateSum,b)
  s = a.main + b
  larger = abs(a.main) >= abs(b)
  x = ifelse(larger,a.main,b)
  y = ifelse(larger,b,a.main)
  return _RateSum(s,a.residual + ((x-s) + y))
end

function _level_pressure!(d,b,r,p,positions,g)
  q = _level_input(r,p)
  exposure = _RateSum()
  for slot in eachindex(g.time)
    time = _value(g.time[slot])
    iszero(time) && continue
    exposure = _add_rate(exposure,_level_weight(r,q,slot)*time)
  end
  d.exposure[b] += _value(exposure)
  for i in eachindex(positions)
    iszero(positions[i]) && continue
    hazard = _RateSum()
    # _level_exposure! records a source only after adding its positive
    # interval. The exposure loop above has populated every such weight.
    @inbounds for k in g.ends[i]+1:g.ends[i+1]
      hazard = _add_level_rate(hazard,r.cache.weights[Int(g.sources[k])])
    end
    d.hazard[b,positions[i]] += _value(hazard)
  end
  d.backends[b] = :intervals
end

_individual_component(r) = r isa SourceRates ? r.external : r
_static_individuals(m) = all(r -> _static_coefficient(_individual_component(r)),values(m.rates))

function _case_statistics!(d,b,m,h,p,roles,path)
  # A pooled product already has a linear-time event calculation.
  # Expanding its pairs would cost quadratic time on a dense roster.
  source = getproperty(m.rates,roles.acquisition.name)
  if _poolable(source,roles.acquisition,m.graph,length(m.initial)) ||
     !_static_individuals(m)
    return _record_rates!(d,b,m,h,p)
  end
  d.backends[b] = :durations
  for (edge,r) in zip(m.graph.transitions,values(m.rates))
    _durations!(d,b,m,h,edge,_individual_component(r))
    if r isa SourceRates
      levels = get(path,:levels,nothing)
      if levels !== nothing && levels[b] !== nothing
        _level_pressure!(d,b,r.pair.f,p,path.positions,levels[b])
      else
        _case_pressure!(d,b,m,h,p,roles,path,r)
      end
    end
  end
end

# Exceptional path for date and feature Metropolis ratios. A change of
# order one can disappear when two large exposures are rounded. Replay
# only the waiting times, since a coefficient alone can have zero hazard
# at an observed jump. Case moves exclude period changes.
function _wide_case_exposure(m,h,p)
  states = copy(h.initial)
  time,stop = _risk_interval(m,h)
  exposure = zero(_ExactRate)
  for k in 1:length(h)+1
    last = k > length(h)
    until = last ? stop : h.events[k].time
    if time < until
      total = zero(_ExactRate)
      for (edge,r) in zip(m.graph.transitions,values(m.rates)), i in eachindex(states)
        states[i] === edge.from || continue
        total = _add_exit(total,m,p,states,1,r,i,1.)
      end
      exposure += total*(_ExactRate(until)-_ExactRate(time))
    end
    last && break
    e = h.events[k]
    states[e.individual] = transition(m.graph,e.transition).to
    time = until
  end
  return exposure
end

# Recompute the marginal score from the final dates. Neither a sequence
# likelihood nor an observation density is present on a case sweep.
function _case_score(problem,m,h,p,roles,dates,incoming=nothing)
  _allowed_path(problem,h) || return nothing
  path = _case_intervals(h,roles,dates,incoming)
  path === nothing && return nothing
  d = _RateStatistics(1,length(h))
  _case_statistics!(d,1,m,h,p,roles,path)
  return _linear_score(problem,h,p,d,(1.,))
end

# Only one evaluation is needed for a completed date or allocation pass.
# Apply the linear multipliers in place of compiling a reusable polynomial.
function _linear_total(row,scale)
  total = _RateSum()
  for i in eachindex(row)
    total = _add_rate(total,_positive_product(row[i],scale[i]))
  end
  return _value(total)
end

function _linear_score(problem,h,p,d,scale)
  value = -_linear_total(d.exposure,scale)
  for k in axes(d.hazard,2)
    rate = _linear_total(view(d.hazard,:,k),scale)
    rate > 0 || return nothing
    if k == 1 && problem.model.conditioning === :first_event
      value += _first_jump(rate,_linear_total(d.first,scale))
    else
      value += log(rate)
    end
  end
  prior = _parameter_prior(problem.model,p,problem.priors)
  score = HistoryScore(value,0.,0.,prior,0.)
  return _supported(problem,h,p,score) ? score : nothing
end
