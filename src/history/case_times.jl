"""
    CaseTimeSweep(; condition_on_network=false)

Visit every free date of a complete one-pass [`CaseReports`](@ref) roster
once in shuffled order. Propose uniformly inside the current report,
latency and stage bounds, with a Metropolis decision at each date.
By default integrate over every possible parent, including for infections
whose possible sources change as a date moves. With
`condition_on_network=true`, restrict dates to preserve the current
network (a temporary draw for ILM). Redraw all retained links at the end.

Requires separate, local, time-independent source rates, hard bounds
alone, distinct dates and no network prior. Under first-event conditioning
everyone must start susceptible and finish removed. Exact durations need
[`ShiftEventTime`](@ref) instead. The dense pair table costs 8n² bytes.
A marginal pass can also store up to 6n² bytes of indices to skip jumps
outside each report window on rosters of 32 through 1,024 individuals.
"""
struct CaseTimeSweep
  condition_on_network::Bool
end
CaseTimeSweep(;condition_on_network=false) = CaseTimeSweep(condition_on_network)
_move_kind(::CaseTimeSweep,problem) = :mh
_move_name(m::CaseTimeSweep) = m.condition_on_network ?
  "CaseTimeSweep(conditional on sources)" : "CaseTimeSweep(marginal)"

function _case_exclusion(problem)
  m = problem.model
  records = problem.case_reports
  _has_case_roster(problem) && records !== nothing ||
    return "A case sweep requires complete CaseReports."
  m isa EpidemicModel{PhyloILM} && return "Sequence evidence depends on both dates and parents."
  m.tnprior === nothing || return "A network prior changes the source probabilities."
  _decomposed(m) || return "A case sweep requires separate source rates."
  isempty(m.changes) && _has_local_rates(m) || return "A case sweep needs local, constant rates."
  problem.law === nothing || return "A case sweep only supports hard report bounds."
  any(d -> d.lower == d.upper, _durations(problem.constraints)) &&
    return "An exact duration needs a joint date update."
  problem.evidence.fixed_paths === nothing || return "Use general date moves with fixed paths."
  pinned = [w.lower for w in problem.constraints.windows if w.lower == w.upper]
  allunique(pinned) || return "Use general date moves for simultaneous events."
  if m.conditioning === :first_event
    roles = _one_pass_edges(m.graph)
    all(==(roles.acquisition.from),m.initial) && records.removals !== nothing &&
      all(t -> t isa Real,records.removals) ||
      return "A first-event case sweep needs susceptible entry and removal of every case."
  end
  return nothing
end

_can_plan_case_sweep(problem) =
  _case_exclusion(problem) === nothing && _date_table_fits(problem) &&
  any(w -> w.lower < w.upper,problem.constraints.windows)

# Only a child's acquisition and the start and end of its parent's
# infectious period constrain a link. Read the current dates each time.
_case_families(n) = (;parents=zeros(Int,n),children=[Int[] for _ in 1:n],
                     options=Pair{Int,Float64}[])

# For a temporary network, only individual indices matter. Use the pair
# table and dates we just computed, in the same order as sample_sources.
function _temporary_parents!(rng,families,events,d,r,acquisition)
  sources = _case_sources(d)
  for e in events
    e.transition === acquisition || continue
    i = e.individual
    options = empty!(families.options)
    outside = r.external[i]
    outside > 0 && push!(options,0 => outside)
    candidates = r.candidates === nothing ? sources : r.candidates[i]
    for j in candidates
      d.onset[j] < e.time <= d.removed[j] || continue
      rate = r.pair[j,i]
      rate > 0 && push!(options,j => rate)
    end
    isempty(options) && error("An acquisition has no supported source")
    parent = first(_draw_rate_origin(rng,options))
    parent == 0 && continue
    families.parents[i] = parent
    push!(families.children[parent],i)
  end
end

function _case_links(rng,m,draw,families,d,roles)
  parents = fill!(families.parents,0)
  children = families.children
  foreach(empty!,children)
  if draw.sources === nothing
    name = roles.acquisition.name
    _temporary_parents!(rng,families,draw.history,d,getproperty(m.rates,name),name)
  else
    for link in draw.sources
      link.source === nothing && continue
      child, parent = link.child.individual,link.source.individual
      parents[child] = parent
      push!(children[parent],child)
    end
  end
  return (;parents,children)
end

function _case_bounds(d,links,i,acquire,onset,lower,upper,latency)
  if acquire && !onset
    lower = max(lower,d.onset[i]-last(latency))
    upper = min(upper,d.onset[i]-first(latency))
  elseif onset && !acquire && isfinite(d.acquired[i])
    lower = max(lower,d.acquired[i]+first(latency))
    upper = min(upper,d.acquired[i]+last(latency))
  end
  onset && (upper = min(upper,d.removed[i]))
  !acquire && !onset && (lower = max(lower,d.onset[i]))
  if links !== nothing
    parent = links.parents[i]
    if acquire && parent != 0
      lower = max(lower,d.onset[parent])
      upper = min(upper,d.removed[parent])
    end
    if !acquire || onset
      for j in links.children[i]
        if onset
          upper = min(upper,d.acquired[j])
        else
          lower = max(lower,d.acquired[j])
        end
      end
    end
  end
  return lower,upper
end

# The survival integral for j -> i is the pair rate times the overlap
# of j's infectious interval with i's susceptible interval. Only one
# row and/or column changes. First-event conditioning omits the wait
# to the earliest acquisition. The final removed state has no exits.
function _case_survival(d,rates,i,acquire,onset,old,new)
  lo,hi = minmax(old,new)
  delta = new-old
  value = 0.0
  if acquire
    # Waiting for the first event is absent from a conditioned target.
    # Split that interval off before multiplying. Subtracting two totals
    # afterwards can lose all the other rates beside one dominant spark.
    if rates.first_event && lo <= minimum(d.acquired)
      other_time,other_rate = Inf,_RateSum()
      for j in eachindex(d.acquired)
        i == j && continue
        other_time = min(other_time,d.acquired[j])
        other_rate = _add_rate(other_rate,rates.outside[j])
      end
      boundary = clamp(other_time,lo,hi)
      value += delta*rates.progression[i] + sign(delta)*(
        (boundary-lo)*_value(other_rate) - (hi-boundary)*rates.outside[i])
    else
      value += delta*(rates.progression[i]-rates.outside[i])
    end
    incoming = 0.0
    @inbounds @simd for j in eachindex(d.onset)
      width = clamp(d.removed[j],lo,hi)-clamp(d.onset[j],lo,hi)
      incoming += rates.pair[j,i]*width
    end
    value -= copysign(incoming,delta)
  end
  if onset || !acquire
    outgoing = 0.0
    @inbounds @simd for j in eachindex(d.acquired)
      width = clamp(d.acquired[j],lo,hi)-lo
      outgoing += rates.pair[i,j]*width
    end
    change = copysign(outgoing,delta) + rates.recovery[i]*delta
    value += onset ? change - rates.progression[i]*delta : -change
  end
  return value
end

# Use the original callbacks and formulas before rounding any sums into
# the pair table. Include the earlier accepted edits of this same sweep.
function _wide_case_survival(m,h,p,events,k,new)
  before = _with_events(h,events)
  after = retime(before,events[k].id,new)
  return Float64(_wide_case_exposure(m,before,p) - _wide_case_exposure(m,after,p))
end

# For a marginal pass, cache the total acquisition hazards. A proposal
# changes the focal jump and any acquisitions crossed by an onset or
# removal. Re-sum after a dominant source leaves to preserve small rates.
function _case_hazard(d,rates,i,time,groups=nothing;skip=0)
  total = _RateSum(rates.outside[i],0.0)
  incoming = groups === nothing ? eachindex(d.onset) : groups.incoming[i]
  @inbounds for j in incoming
    if j != skip && d.onset[j] < time <= d.removed[j]
      total = _add_rate(total,rates.pair[j,i])
    end
  end
  return _value(total)
end

function _case_jumps!(pending,hazards,peaks,d,rates,i,acquire,onset,old,new,groups=nothing)
  empty!(pending)
  value = 0.0
  if acquire
    hazard = _case_hazard(d,rates,i,new,groups)
    hazard > 0 || return -Inf
    value += log(hazard) - log(hazards[i])
    push!(pending,(i,hazard,hazard))
  end
  if onset || !acquire
    lo,hi = minmax(old,new)
    add = onset == (new < old)
    outgoing = groups === nothing ? eachindex(d.acquired) : (onset ? groups.entry[i] : groups.exit[i])
    @inbounds for index in outgoing
      j = Int(index)
      lo < d.acquired[j] <= hi || continue
      rate = rates.pair[i,j]
      iszero(rate) && continue
      before = hazards[j]
      after = add ? before+rate : before-rate
      # Compare to the peak since the last fresh sum. Several moderate
      # departures can otherwise leave a spurious positive hazard.
      peak = max(peaks[j],after)
      if !add && after <= peak/64
        after = _case_hazard(d,rates,j,d.acquired[j],groups;skip=i)
        peak = after
      end
      after > 0 || return -Inf
      value += log(after)-log(before)
      push!(pending,(j,after,peak))
    end
  end
  return value
end

# A marginal pass only needs to revisit jumps that could change given
# the fixed report windows. Preserve roster order when summing hazards.
function _case_groups(limits,roles,initial)
  n = length(initial)
  # Three lists per person, each with at most n two-byte indices.
  32 <= n <= 1024 || return nothing
  absent = (Inf,-Inf)
  windows(edge) = [edge === nothing ? absent : get(limits,(i,edge.name),absent)
                   for i in 1:n]
  acquisitions = windows(roles.acquisition)
  onsets = windows(roles.onset)
  exits = windows(roles.removal)

  # A source can contribute to i's jump only if its infectious interval
  # can overlap i's acquisition window. Entry and censoring are open ends.
  start = [initial[j] === roles.onset.to ? -Inf : first(onsets[j]) for j in 1:n]
  stop = [exits[j] === absent ? Inf : last(exits[j]) for j in 1:n]
  incoming = [UInt16[j for j in 1:n if start[j] < hi && stop[j] >= lo]
              for (lo,hi) in acquisitions]

  # An onset or removal can cross only acquisitions in its own window.
  function crossings((lo,hi))
    lo < hi || return UInt16[]
    return UInt16[j for j in 1:n if lo < last(acquisitions[j]) && first(acquisitions[j]) <= hi]
  end
  return (;incoming,entry=map(crossings,onsets),exit=map(crossings,exits))
end

function _case_setup(problem,conditional=false)
  reason = _case_exclusion(problem)
  reason === nothing || throw(ArgumentError(reason))
  n = length(problem.model.initial)
  limits = Dict((w.individual,w.transition) => (w.lower,w.upper) for w in problem.constraints.windows)
  latency = something(problem.case_reports.latency,(0.0,Inf))
  roles = _one_pass_edges(problem.model.graph)
  earliest = [first(get(limits,(i,roles.onset.name),(-Inf,Inf))) for i in 1:n]
  latest = [last(get(limits,(i,roles.acquisition.name),(-Inf,Inf))) for i in 1:n]
  # Each prepared move belongs to one chain. The History constructor
  # copies its input events, so these buffers never alias retained draws.
  scratch = (;events=Event[],order=Int[],times=Set{Float64}(),families=_case_families(n),
              pending=Tuple{Int,Float64,Float64}[])
  groups = conditional ? nothing : _case_groups(limits,roles,problem.model.initial)
  return (;roles,limits,latency,bounds=(;earliest,latest),scratch,groups)
end

function _prepare_move(mc,problem,move::CaseTimeSweep,index)
  label = string(index," ",_move_name(move))
  stats = get!(() -> _MoveStats(:mh),mc.stats,label)
  return (move=move,stats=stats,block=nothing,setup=_case_setup(problem,move.condition_on_network))
end

function _sweep_dates(rng,move,problem,draw,work,stats,setup)
  started = time_ns()
  m,h,p = problem.model,draw.history,draw.parameters
  (;roles,limits,latency,scratch) = setup
  dates = _case_dates(h,roles)
  rates = _case_rates(m,p,dates,roles,_date_pairs!(work,individuals(h));bounds=setup.bounds)
  fixed = _case_model(m,roles,rates)
  links = move.condition_on_network ? _case_links(rng,fixed,draw,scratch.families,dates,roles) : nothing
  hazards = links === nothing ? [isfinite(t) ? _case_hazard(dates,rates,i,t,setup.groups) : 0.0
                                for (i,t) in enumerate(dates.acquired)] : nothing
  peaks = hazards === nothing ? nothing : copy(hazards)
  pending = empty!(scratch.pending)
  # One deletion and insertion per accepted date otherwise repeatedly
  # grows the hash table as the pass proceeds.
  times = sizehint!(empty!(scratch.times),2length(h))
  for e in h
    push!(times,e.time)
  end
  length(times) == length(h) || throw(ArgumentError("A case sweep needs distinct dates."))
  events = copyto!(resize!(scratch.events,length(h)),h.events)
  order = copyto!(resize!(scratch.order,length(h)),eachindex(events))
  wide = _wide_replay(draw.score.epidemic)
  for k in shuffle!(rng,order)
    e = events[k]
    i,old = e.individual,e.time
    lo,hi = limits[i,e.transition]
    lo < hi || continue
    acquire = e.transition === roles.acquisition.name
    onset = e.transition === roles.onset.name
    lo,hi = _case_bounds(dates,links,i,acquire,onset,lo,hi,latency)
    new = _time_key(lo + rand(rng)*(hi-lo))
    outcome = :infeasible
    if lo < new < hi && !(new in times)
      ratio = wide ? _wide_case_survival(m,h,p,events,k,new) :
                     _case_survival(dates,rates,i,acquire,onset,old,new)
      if links === nothing
        ratio += _case_jumps!(pending,hazards,peaks,dates,rates,i,acquire,onset,old,new,setup.groups)
      end
      if log(rand(rng)) < ratio
        _case_vector(dates,roles,e)[i] = new
        events[k] = Event(new,e)
        delete!(times,old)
        push!(times,new)
        for (j,hazard,peak) in pending
          hazards[j],peaks[j] = hazard,peak
        end
        outcome = :accepted
      else
        outcome = :rejected
      end
    end
    if stats !== nothing
      stats.attempted_dates === nothing && (stats.attempted_dates = Set{Int}())
      push!(stats.attempted_dates,e.id)
      _count_move!(stats,outcome,outcome === :accepted,started)
      started = time_ns()
    end
  end
  return _with_events(h,events),fixed,dates,started
end

function _case_sweep(rng,move,problem,draw,work,stats,setup)
  next,fixed,dates,started = _sweep_dates(rng,move,problem,draw,work,stats,setup)
  p = draw.parameters
  score = _case_score(problem,fixed,next,p,setup.roles,dates)
  score === nothing && error("A case sweep produced a history outside support")
  result = _restore_sources(rng,fixed,next,p,score)
  stats === nothing || (stats.nanoseconds += time_ns()-started)
  return _accepted(work,result)
end

apply_move(rng,move::CaseTimeSweep,problem,draw,work) =
  _case_sweep(rng,move,problem,draw,work,nothing,_case_setup(problem,move.condition_on_network))
_apply_step(rng,move::CaseTimeSweep,step,problem,old,work,interval) =
  _case_sweep(rng,move,problem,old,work,step.stats,step.setup)
