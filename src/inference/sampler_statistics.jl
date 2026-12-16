function _count_changes!(stats, mc, events, network)
  stats.changed_times, stats.finite_times = _diagnostic_event_changes(mc.events[end], events)
  previous = mc.transmission_network[end]
  for j in eachindex(network.external)
    a, b = _diagnostic_parent(previous, j), _diagnostic_parent(network, j)
    if a != b
      stats.changed_parents += 1
      stats.changed_edges += (a > 0) + (b > 0)
    end
  end
end

function _block_row(id, name, rows, retained, block)
  available = length(rows) == length(retained)
  blocks = [getproperty(s, block) for s in rows]
  total(field) = available ? sum(b -> getproperty(b, field), blocks) : missing
  event = block == :events && available
  network = block == :network && available
  sizes = event ? Int[k for b in blocks for k in b.sizes] : Int[]
  fractions = event ? [s.changed_times/s.finite_times for s in rows if s.finite_times > 0] : Float64[]
  return (chain=id, block=name, sweeps=length(retained), proposals=total(:proposals),
          accepted=total(:accepted), support_failures=total(:support_failures),
          draws=total(:draws), changes=total(:changes), likelihood_calls=total(:likelihood_calls),
          sequence_calls=total(:sequence_calls), seconds=total(:seconds),
          mean_batch_size=isempty(sizes) ? missing : mean(sizes),
          max_batch_size=isempty(sizes) ? missing : maximum(sizes),
          mean_event_change_fraction=isempty(fractions) ? missing : mean(fractions),
          no_event_change_fraction=event ? count(s -> s.changed_times == 0, rows)/length(rows) : missing,
          changed_parents=network ? sum(s -> s.changed_parents, rows) : missing,
          changed_internal_edges=network ? sum(s -> s.changed_edges, rows) : missing)
end

"""
    sampler_statistics(mcmc; burnin=0)

Counts and elapsed seconds by chain and block, across all retained sweeps.
`proposals` and `accepted` count Metropolis decisions. `draws` counts direct
refreshes such as a whole TN network draw, an event Gibbs update or one
complete slice transition. `changes` counts updates that changed the block.
A coupled parent proposal shares its Metropolis decision with the time block.
For SIR reversals this block includes individual decisions and any final
sequence check. A later reversal can undo an earlier one in the same sweep.
`changed_parents` counts recipients with a different source at the end of
the sweep. Replacing one named parent by another changes two internal edges.

`likelihood_calls` counts epidemic replays including rates-only refreshes,
and `sequence_calls` counts evaluations of the sequence likelihood. Time
excludes setup, saving and adaptation. If a retained interval lacks counters,
its totals are missing. Use `diagnostic_movement` for old chains.
"""
function sampler_statistics(mcmc::MCMC; burnin::Integer=0)
  sweeps = _diagnostic_sweeps(mcmc.markov_chains, burnin)
  rows = NamedTuple[]
  for (id, mc) in enumerate(mcmc.markov_chains)
    retained = sweeps[id]
    records = filter(r -> r.iteration in retained, mc.statistics)
    _block_rows!(rows, id, records, retained, mc.substitution_model !== nothing)
  end
  return _block_table(rows)
end

function _block_rows!(rows, id, records, retained, has_substitution)
  joint = !isempty(records) && all(s -> s.joint, records)
  mixed = !joint && any(s -> s.joint, records)
  risk = joint ? :joint_parameters : mixed ? :risk_or_joint : :risk
  push!(rows, _block_row(id, risk, records, retained, :risk))
  if has_substitution && !joint
    push!(rows, _block_row(id, :substitution, records, retained, :substitution))
  end
  for block in (:events, :network)
    push!(rows, _block_row(id, block, records, retained, block))
  end
  return rows
end

function _block_table(rows)
  return DataFrame([name => [row[name] for row in rows] for name in keys(first(rows))])
end
