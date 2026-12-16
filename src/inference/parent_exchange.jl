# Pick the edge j -> k by drawing its recipient from the fixed set of
# acquisitions. A changed edge must have positive weight under both
# sources. The candidates and the edge j -> k survive the exchange, so
# the reverse step picks the same subset with the same probability.
function _exchange_candidates!(eligible, parents, k, rates, prior)
  empty!(eligible)
  j = parents[k]
  j > 0 || return eligible
  for id in eachindex(parents)
    (id == j || id == k) && continue
    if (parents[id] == j || parents[id] == k) &&
       _transmission_weight(rates, prior, j, id) > 0 &&
       _transmission_weight(rates, prior, k, id) > 0
      push!(eligible, id)
    end
  end
  return eligible
end

function _exchange_sources!(parents, k, children)
  j = parents[k]
  for id in children
    parents[id] = parents[id] == j ? k : j
  end
end

function _exchange_parents!(rng, s, m, rates, ids, attempts, stats)
  parents = [_diagnostic_parent(s.network, i) for i in eachindex(s.network.external)]
  eligible = Int[]
  proposed = accepted = changed = 0
  for _ in 1:attempts
    k = rand(rng, ids)
    _exchange_candidates!(eligible, parents, k, rates, m.transmission_network_prior)
    length(eligible) >= 2 || continue
    # A third child can strongly prefer its current parent. Mix moves of
    # the whole group with moves of just two children, sampled uniformly.
    children = length(eligible) > 2 && rand(rng, Bool) ?
               sample(rng, eligible, 2; replace=false) : eligible
    _exchange_sources!(parents, k, children)
    network = _parents_network(parents)
    proposed += 1
    terms = _parent_terms(m, network, rates, ids)
    # No source was drawn from its conditional. Every reassigned child
    # contributes to this ratio, even if both had the same original parent.
    delta = sum(id -> terms[id] - s.terms[id], children)
    seq = _sequence_score(m, s.events, network, s.substitution, stats)
    if isfinite(seq) && log(rand(rng)) <= delta + (seq - s.sequence)
      accepted += 1
      changed += length(children)
      s.network, s.sequence, s.terms = network, seq, terms
    else
      stats.support_failures += !isfinite(seq)
      _exchange_sources!(parents, k, children)
    end
  end
  stats.proposals += proposed
  stats.accepted += accepted
  stats.changes += accepted
  stats.info = (exchange_attempts=attempts, exchange_proposals=proposed,
                exchange_accepted=accepted, exchange_reassignments=changed)
end
