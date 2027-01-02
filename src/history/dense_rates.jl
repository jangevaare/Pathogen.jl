# Exact calculations for static coefficients. Each path uses the same
# pre-jump convention and returns the same exposure and jump statistics.
_static_coefficient(r) = r isa Union{Real,AbstractVector}
_static_coefficient(r::SourceRates) =
  r.pair isa Matrix{Float64} && r.candidates === nothing && _static_coefficient(r.external)
_static_value(x::Real,i) = Float64(x)
_static_value(x::AbstractVector,i) = Float64(x[i])

function _risk_interval(m,h)
  m.conditioning === :fixed && return m.window
  isempty(h.events) && return (m.window[1],m.window[1])
  return (first(h.events).time,last(h.events).time)
end

# Sum each person's time at risk directly. This includes a final interval
# for every person who never leaves the origin state of this transition.
function _durations!(d,b,m,h,edge,x)
  x isa Real && iszero(x) && return
  start, stop = _risk_interval(m,h)
  entered = fill(start,length(m.initial))
  active = m.initial .== edge.from
  exposure = _RateSum()
  if m.conditioning === :first_event && !isempty(h.events)
    for i in eachindex(active)
      active[i] && (d.first[b] += _static_value(x,i))
    end
  end
  for (k,e) in enumerate(h)
    i = e.individual
    tr = transition(m.graph,e.transition)
    if tr.from === edge.from
      w = _static_value(x,i)
      exposure = _add_rate(exposure,w*(e.time-entered[i]))
      tr.name === edge.name && (d.hazard[b,k] += w)
      active[i] = false
    end
    if tr.to === edge.from
      entered[i] = e.time
      active[i] = true
    end
  end
  for i in eachindex(active)
    if active[i]
      exposure = _add_rate(exposure,_static_value(x,i)*(stop-entered[i]))
    end
  end
  d.exposure[b] += _value(exposure)
end

# Recipients are contiguous in a column of the transposed matrix.
# Keep zero support exact on the departure of the last active source.
function _change_source!(pressure,counts,peaks,residuals,columns,j,sign)
  @inbounds for i in eachindex(pressure)
    i == j && continue
    w = columns[i,j]
    iszero(w) && continue
    counts[i] += sign
    old = pressure[i]
    s = counts[i] == 0 ? _RateSum() :
        _renormalize(_add_rate(_RateSum(old,residuals[i]), sign*w))
    new = s.main
    # A series of moderate decreases can leave a residual with as
    # little precision as one dominant departure.
    if counts[i] > 0 && _cancellation(peaks[i],new)
      return false
    end
    peaks[i] = counts[i] == 0 ? 0.0 : max(peaks[i],new)
    pressure[i] = new
    residuals[i] = s.residual
  end
  return true
end

function _receiver_sum(pressure,recipients)
  total = 0.0
  @inbounds @simd for i in eachindex(pressure)
    total += ifelse(recipients[i],pressure[i],0.0)
  end
  return total
end

function _event_pressure!(d,b,m,h,edge,K,maxbytes)
  n = length(m.initial)
  # A small number of source changes cannot amortize a dense copy.
  columns = n <= div(maxbytes,8*n) && length(h.events) >= n ?
            permutedims(K) : transpose(K)
  pressure = zeros(n)
  counts = zeros(Int,n)
  peaks = zeros(n)
  residuals = zeros(n)
  infectious = m.graph.infectious
  recipients = [s === edge.from for s in m.initial]
  for j in eachindex(m.initial)
    if m.initial[j] in infectious
      _change_source!(pressure,counts,peaks,residuals,columns,j,1) || return false
    end
  end
  total = _receiver_sum(pressure,recipients)
  if m.conditioning === :first_event && !isempty(h.events)
    d.first[b] += total
  end
  time, stop = _risk_interval(m,h)
  exposure = _RateSum()
  for (k,e) in enumerate(h)
    i = e.individual
    tr = transition(m.graph,e.transition)
    exposure = _add_rate(exposure,total*(e.time-time))
    tr.name === edge.name && (d.hazard[b,k] += pressure[i])
    before, after = tr.from in infectious, tr.to in infectious
    recipients[i] = tr.to === edge.from
    if before != after
      _change_source!(pressure,counts,peaks,residuals,columns,i,after ? 1 : -1) || return false
    end
    if before != after || (tr.from === edge.from) != recipients[i]
      total = _receiver_sum(pressure,recipients)
    end
    time = e.time
  end
  d.exposure[b] += _value(_add_rate(exposure,total*(stop-time)))
  return true
end

# A block is a group of consecutive jumps. Keep both initial indicator
# columns, X for sources and S for recipients. F=K'X and G=K*S give
# incoming and outgoing rates at the left boundary of each block.
function _block_states!(X,S,sources,recipients,m,h,edge,first,width)
  for col in axes(X,2)
    X[:,col] = sources
    S[:,col] = recipients
    lo = first+(col-1)*width
    for k in lo:min(lo+width-1,length(h.events))
      e = h.events[k]
      tr = transition(m.graph,e.transition)
      sources[e.individual] = tr.to in m.graph.infectious
      recipients[e.individual] = tr.to === edge.from
    end
  end
end

# BLAS only returns a rounded column. If a correction leaves a small
# fraction, use a compensated calculation from individual contributions.
_block_loss(peak,left) = peak > 0 && left <= peak/64

function _block_pressure!(d,b,m,h,edge,K,width,maxbytes)
  # With a nonzero diagonal an indicator can include the focal person.
  # Use the self-excluding event loop instead of subtracting a large term.
  n = length(m.initial)
  all(i -> iszero(K[i,i]),1:n) || return false
  blocks = max(1,cld(length(h.events),width))
  batch = min(blocks,div(maxbytes,4*8*n))
  batch > 0 || return false
  sources = [s in m.graph.infectious for s in m.initial]
  recipients = [s === edge.from for s in m.initial]
  time, stop = _risk_interval(m,h)
  changes = zeros(Int,3,width)
  exposure, total = _RateSum(), _RateSum()
  X, S, F, G = [zeros(n,batch) for _ in 1:4]
  for group in 1:batch:blocks
    used = min(batch,blocks-group+1)
    first = (group-1)*width+1
    xs, ss = view(X,:,1:used), view(S,:,1:used)
    _block_states!(xs,ss,sources,recipients,m,h,edge,first,width)
    mul!(view(F,:,1:used),transpose(K),xs)
    mul!(view(G,:,1:used),K,ss)
    for col in 1:used
      lo = first+(col-1)*width
      total = _RateSum(dot(view(F,:,col),view(S,:,col)),0.0)
      peak = _value(total)
      if lo == 1 && m.conditioning === :first_event && !isempty(h.events)
        d.first[b] += _value(total)
      end
      for k in lo:min(lo+width-1,length(h.events))
        e = h.events[k]
        i = e.individual
        tr = transition(m.graph,e.transition)
        exposure = _add_rate(exposure,_value(total)*(e.time-time))
        # Correct both rates for every earlier change in the block.
        f, g = F[i,col], G[i,col]
        peakf, peakg = f, g
        for t in 1:k-lo
          j = changes[1,t]
          f += changes[2,t]*K[j,i]
          g += changes[3,t]*K[i,j]
          peakf, peakg = max(peakf,f), max(peakg,g)
        end
        (_block_loss(peakf,f) || _block_loss(peakg,g)) && return false
        tr.name === edge.name && (d.hazard[b,k] += f)
        dx = Int(tr.to in m.graph.infectious)-Int(tr.from in m.graph.infectious)
        ds = Int(tr.to === edge.from)-Int(tr.from === edge.from)
        t = k-lo+1
        changes[1,t],changes[2,t],changes[3,t] = i,dx,ds
        # The cross term dx*ds*K[i,i] is zero by construction.
        total = _add_rate(_add_rate(total,ds*f),dx*g)
        _block_loss(peak,_value(total)) && return false
        peak = max(peak,_value(total))
        time = e.time
      end
    end
  end
  d.exposure[b] += _value(_add_rate(exposure,_value(total)*(stop-time)))
  return true
end

function _static_rates!(d,b,m,h,backend,blocksize,maxbytes)
  n = length(m.initial)
  n > 0 && all(_static_coefficient, values(m.rates)) || return false
  method = :durations
  for (edge,rate) in zip(m.graph.transitions,values(m.rates))
    x = rate isa SourceRates ? rate.external : rate
    _durations!(d,b,m,h,edge,x)
    rate isa SourceRates || continue
    K = rate.pair
    if backend === :blocks
      # The change list holds three machine integers per event.
      width = min(blocksize,max(1,length(h.events)))
      allowance = maxbytes-3*sizeof(Int)*width
      allowance > 0 || return false
      _block_pressure!(d,b,m,h,edge,K,width,allowance) || return false
      method = :blocks
    else
      _event_pressure!(d,b,m,h,edge,K,maxbytes) || return false
      method = :events
    end
  end
  d.backends[b] = method
  return true
end
