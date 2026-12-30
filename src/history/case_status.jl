# On a complete SI roster one uncertain acquisition is the whole
# unknown path. Marginalize parents, including on a TNILM draw.
function _si_status_roster(problem)
  m = problem.model
  return _has_case_roster(problem) && length(m.graph.transitions) == 1 &&
         m.conditioning === :fixed && problem.nmax == typemax(Int) &&
         _case_exclusion(problem) === nothing
end

function _si_status_window(c,i)
  rows = _window_rows(c,i)
  length(rows) == 1 || return false
  w = c.windows[only(rows)]
  return w.individual == i && w.lower < w.upper
end

# The scratch space and any feature cache belong to this reader only.
function _status_reader(problem)
  if _si_status_roster(problem)
    cached = _with_rate_cache(problem)
    work = LikelihoodWorkspace(cached.model)
    # An infectious entry case has no report window. Keep the usual
    # unconstrained path calculation available for that question.
    return (draw,i,time) -> _si_status_window(problem.constraints,i) ?
      _si_status(cached,draw,i,time,work) : _conditional_status(problem,draw,i,time)
  end
  return (draw,i,time) -> _conditional_status(problem,draw,i,time)
end

# A caller can supply a date sampled under another set of rates. Only
# the other paths need support. Insert i as early as possible inside
# its window. Under local SI rates this can only add potential parents
# at later jumps, so failure rules out every placement.
function _check_si_support(problem,h,p,i)
  m = problem.model
  edge = only(m.graph.transitions)
  rates = only(values(m.rates))
  lo,hi = _conditional_time_bounds(problem,h,only(events_for(h,i)))
  states = copy(h.initial)
  possible(j) = _hazard(rates,m,p,j,states,1,nothing,nothing) > 0
  failure() = throw(ArgumentError("The other paths lack support for every date in this SI window"))
  for e in h
    j = e.individual
    j == i && continue
    if states[i] === edge.from && e.time > lo
      if possible(i)
        states[i] = edge.to
      elseif e.time >= hi
        failure()
      end
    end
    possible(j) || failure()
    states[j] = edge.to
  end
  states[i] === edge.to || possible(i) || failure()
  return nothing
end

# Dense SI, local fixed rates. As a fixed event crosses the selected
# time, its recipient becomes a possible source and stops being at risk.
# Each outgoing rate disappears and each incoming rate enters once.
function _si_time_pieces(m,h,p,event,lo,hi,r)
  r.candidates === nothing && _sparse_pairs(r.pair) === nothing || return nothing
  n = length(h.initial)
  i = event.individual
  edge = transition(m.graph,event.transition)
  states = copy(h.initial)
  weights = _bind_pair(r.pair,p)
  outgoing = zeros(n)
  for e in h
    e.time > lo && break
    e.id == event.id || (states[e.individual] = edge.to)
  end
  total = _RateSum()
  hazard = _RateSum(_individual_rate(r.external,p,m.population,i,states,1),0.)
  for j in eachindex(states)
    i == j && continue
    if states[j] === edge.to
      hazard = _add_rate(hazard,_pair_rate(weights,p,m.population,i,j,states,1))
    else
      states[i] = edge.to
      rate = _pair_rate(weights,p,m.population,j,i,states,1)
      states[i] = edge.from
      outgoing[j] = rate
      total = _add_rate(total,rate)
    end
  end
  slope = _add_rate(_add_rate(total,-hazard.main),-hazard.residual)
  pieces = _TimePiece[]
  width = hi-lo
  for e in h
    e.time >= hi && break
    (e.time <= lo || e.id == event.id) && continue
    j = e.individual
    after = outgoing[j]
    before = if iszero(after)
      0.
    else
      # Compare the other person's hazard with and without i.
      base = _hazard(r,m,p,j,states,1,nothing,nothing)
      isfinite(base+after) || return nothing
      ratio = after/base
      isfinite(ratio) ? -log1p(ratio) : log(base)-log(base+after)
    end
    isfinite(_value(hazard)) || return nothing
    push!(pieces,_TimePiece(lo,e.time,slope,log(_value(hazard)),before,0.))
    states[j] = edge.to
    rate = _pair_rate(weights,p,m.population,i,j,states,1)
    hazard = _add_rate(hazard,rate)
    slope = _add_rate(_add_rate(slope,-after),-rate)
    lo = e.time
  end
  # The largest incoming hazard is at the right and the largest
  # outgoing sum at the left. Use the general widened difference if
  # a small change could be lost beside these two terms.
  scale = max(_value(total),_value(hazard))*width
  isfinite(scale) && !_wide_replay(scale) || return nothing
  push!(pieces,_TimePiece(lo,hi,slope,log(_value(hazard)),0.,0.))
  return pieces
end

# Split each segment's mass at time and integrate both sides from their
# respective high-density endpoint. Form the two tails separately.
function _segment_status(segments,time)
  isempty(segments) && throw(ArgumentError("No supported date in the report window"))
  best = first(segments).logmass
  for seg in segments
    _log_difference(seg.logmass,best) > 0 && (best = seg.logmass)
  end
  earlier,later = _RateSum(),_RateSum()
  for seg in segments
    mass = _log_difference(seg.logmass,best)
    if time <= seg.left
      later = _add_rate(later,exp(mass))
    elseif time >= seg.right
      earlier = _add_rate(earlier,exp(mass))
    else
      l,r = time-seg.left,seg.right-time
      slope = seg.slope
      z = mass - _time_logscale(slope,seg.right-seg.left)
      before = z + _time_logscale(slope,l) - max(slope,0.)*r
      after = z + _time_logscale(slope,r) + min(slope,0.)*l
      earlier = _add_rate(earlier,Float64(exp(before)))
      later = _add_rate(later,Float64(exp(after)))
    end
  end
  a,b = _value(earlier),_value(later)
  return (a/(a+b),b/(a+b))
end

function _si_status(problem,draw,i,time,work)
  m,h = problem.model,draw.history
  _check_history(m,h)
  h.ties === :course && any(k -> h.events[k-1].time == h.events[k].time,2:length(h)) &&
    throw(ArgumentError("Conditional SI status needs distinct event dates"))
  p = _fit_parameters(problem,draw)
  event = only(events_for(h,i))
  lo,hi = _conditional_time_bounds(problem,h,event)
  earlier,later = if time <= lo
    (0.,1.)
  elseif time >= hi
    (1.,0.)
  else
    pieces = _si_time_pieces(m,h,p,event,lo,hi,only(values(m.rates)))
    if pieces === nothing
      path = (;history=h,parameters=p,sources=nothing)
      pieces = _time_pieces(problem,path,work,event,lo,hi)
    end
    t = time == Float64(time) ? Float64(time) : BigFloat(time)
    _segment_status(_time_segments(pieces),t)
  end
  edge = only(m.graph.transitions)
  return (;ever=earlier,infectious=earlier,states=Dict(edge.from=>later,edge.to=>earlier))
end
