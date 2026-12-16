# Reverse the transmission P -> C without changing the times of the two
# branching points. From P's original infection a until C's original
# infection b, C now carries the lineage. Assign P's transmissions during
# that interval to C. After b each retains its own descendants and sample.
function _reverse_transmission!(e, parents, c)
  p = parents[c]
  a, b = e.infection[p], e.infection[c]
  for k in eachindex(parents)
    if parents[k] == p && a < e.infection[k] < b
      parents[k] = c
    end
  end
  parents[c], parents[p] = parents[p], c
  e.infection[c], e.infection[p] = a, b
  return nothing
end

function _parents_network(parents)
  network = TransmissionNetwork(length(parents))
  for (id, source) in enumerate(parents)
    if source == 0
      network.external[id] = true
    elseif source > 0
      network.internal[source,id] = true
    end
  end
  return network
end

# For a fixed risk vector the parent-conditioned epidemic density has
# one selected rate per jump. The only survival integral that changes
# is over (a,b), where one infectious and one susceptible person trade
# places. The first and last event times and initial total stay fixed.
function _sir_reversal_logratio(e, parents, obs, extents, rates, c)
  p = parents[c]
  p > 0 || return -Inf
  a, b = e.infection[p], e.infection[c]
  isfinite(a) && isfinite(b) && a < b || return -Inf
  lo, hi = extents.infection
  for k in (p, c)
    t = obs.infection[k]
    # Both samples must be on the two separate lineages after the split.
    # This restriction and the tie check below are symmetric in P and C.
    t - hi <= a && b <= t - lo && b < t && b < _until_time(e.removal[k]) || return -Inf
  end
  h = parents[p]
  w = rates.pair
  ep, ec = rates.sparks[p], rates.sparks[c]
  old = h == 0 ? ep : w[h,p]
  new = h == 0 ? ec : w[h,c]
  new > 0 && w[c,p] > 0 || return -Inf
  logratio = log(new) - log(old) + log(w[c,p]) - log(w[p,c])

  # Accumulate old minus new integrated hazards. Use the same compensated
  # sum as the time conditionals when two people are very close together.
  gap = b - a
  delta = _RateSum()
  for d in (rates.removal[p] - rates.removal[c], ec - ep, w[p,c] - w[c,p])
    delta = _add_rate(delta, d * gap)
  end
  for k in eachindex(parents)
    (k == p || k == c) && continue
    t = _until_time(e.infection[k])
    (t == a || t == b) && return -Inf
    if parents[k] == p && a < t < b
      w[c,k] > 0 || return -Inf
      logratio += log(w[c,k]) - log(w[p,k])
    end
    susceptible = max(0.0, min(t,b) - a)
    infectious = max(0.0, min(_until_time(e.removal[k]),b) - max(t,a))
    delta = _add_rate(delta, (w[p,k] - w[c,k]) * susceptible)
    delta = _add_rate(delta, (w[k,c] - w[k,p]) * infectious)
  end
  result = (delta.main + logratio) + delta.residual
  isfinite(result) || throw(ArgumentError("Nonfinite SIR reversal score"))
  return result
end

function _sir_reversals!(rng, s, m, rates, infections, steps, stats)
  isempty(infections) && return
  e = copy(s.events)
  parents = [_diagnostic_parent(s.network, i) for i in eachindex(e.infection)]
  accepted, failures = 0, 0
  for _ in 1:steps
    # Choose from all finite infections with replacement. The inverse
    # chooses the old parent as recipient with exactly the same probability.
    c = rand(rng, infections)
    ratio = _sir_reversal_logratio(e, parents, m.event_observations, m.event_extents, rates, c)
    if ratio == -Inf
      failures += 1
    elseif log(rand(rng)) <= ratio
      _reverse_transmission!(e, parents, c)
      accepted += 1
    end
  end
  stats.proposals += steps
  stats.accepted += accepted
  stats.support_failures += failures
  append!(stats.sizes, fill(2, steps))
  keep = accepted > 0
  if keep
    network = _parents_network(parents)
    if s.substitution !== nothing
      # A power of the same reversible epidemic kernel is reversible.
      # Check the sequence factor once for the whole proposal, even though
      # a reversal normally gives the same dated genealogy.
      stats.proposals += 1
      seq = _sequence_score(m, e, network, s.substitution, stats)
      keep = isfinite(seq) && log(rand(rng)) <= seq - s.sequence
      stats.support_failures += !isfinite(seq)
      if keep
        stats.accepted += 1
        s.sequence = seq
      end
    end
    if keep
      s.events, s.network = e, network
      stats.changes += accepted
    end
  end
  stats.info = merge(stats.info, (reversal_proposals=steps, reversal_accepted=accepted,
    reversal_support_failures=failures, reversals_kept=keep ? accepted : 0))
end
