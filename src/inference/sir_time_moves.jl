"""
    SIRTimeGibbs(; link_rate=Inf, infection_window=Inf, sequence_batches=5,
                   shift=false, swap_rate=Inf, reversals=0)

Update every finite SIR date from its piecewise exponential conditional
given the current parents and parameters. No network prior is allowed.
The risk functions must specify fixed finite nonnegative rates for all
possible source and recipient pairs. Observation windows must be finite.
Mark transitions before follow-up with `-Inf` consistently with the starting
states. A missing date (`NaN`) denotes a transition that never occurred.

A finite `link_rate` also moves sets of infection dates together. Link a
parent and child when their transmission rate is at least this value and
both infection dates are finite. Individual updates still change their gaps.

The default `infection_window=Inf` uses the full conditional interval. A
positive finite width limits how far the proposed infections travel, which
can help a batch pass a sequence-likelihood check. Each update first draws
a uniform interval of that width containing its current time. This extra
Gibbs variable preserves the marginal target. Removals use the full line.

In PhyloILM, `sequence_batches` splits the shuffled infection updates into
separate sequence-likelihood decisions. Removals use a separate batch.
Use the independent `ParentMove()`. In TN-ILM, use a network-conditioned
update (selected automatically) and optionally redraw a common time offset
with `shift=true`. A finite `swap_rate` also proposes one exchange of
infection dates between people with overlapping reporting windows and
transmission rates at least this large in both directions. TN-ILM sums
over parents for this decision and immediately redraws the network.

For either model, `reversals` attempts to reverse a parent and child
while preserving their two branching times. A parent that transmitted to
others before infecting this child hands those earlier transmissions to
the child. Both observations must be after the later branching time.
PhyloILM checks the sequence likelihood once for the whole reversal batch.
"""
struct SIRTimeGibbs <: AbstractEventUpdate
  link_rate::Float64
  infection_window::Float64
  sequence_batches::Int
  shift::Bool
  swap_rate::Float64
  reversals::Int
  function SIRTimeGibbs(; link_rate::Real=Inf, infection_window::Real=Inf,
                         sequence_batches::Integer=5, shift::Bool=false, swap_rate::Real=Inf,
                         reversals::Integer=0)
    link_rate >= 0 || throw(ArgumentError("The link rate must be nonnegative"))
    width = Float64(infection_window)
    width > 0 || throw(ArgumentError("The infection window must be positive"))
    sequence_batches > 0 || throw(ArgumentError("Use at least one sequence batch"))
    swap_rate >= 0 || throw(ArgumentError("The minimum swap rate must be nonnegative"))
    reversals >= 0 || throw(ArgumentError("The number of reversal steps must be nonnegative"))
    return new(Float64(link_rate), width, Int(sequence_batches), shift, Float64(swap_rate),
               Int(reversals))
  end
end

_default_network(::SIRTimeGibbs) = ConditionalNetworkDraw(true)

function _check_events(move::SIRTimeGibbs, m::MCMC{S}, network) where S
  S == SIR || throw(ArgumentError("SIRTimeGibbs requires SIR"))
  m.transmission_network_prior === nothing ||
    throw(ArgumentError("SIRTimeGibbs does not support a network prior"))
  _conditioned(network) && !_coupled(network) ||
    throw(ArgumentError("SIRTimeGibbs requires fixed parents during the event update"))
  move.shift && network isa ParentMove &&
    throw(ArgumentError("The common offset can change the sequence likelihood"))
  isfinite(move.swap_rate) && network isa ParentMove &&
    throw(ArgumentError("Exchanging infection dates requires a full TN-ILM network redraw"))
  for bounds in (m.event_extents.infection, m.event_extents.removal)
    0 <= bounds[1] <= bounds[2] && isfinite(bounds[2]) ||
      throw(ArgumentError("SIRTimeGibbs requires finite nonnegative delay bounds"))
  end
end

function _event_plan(rng, ::SIRTimeGibbs, e, starting_states)
  # Replay starts from the supplied states. The integrated hazard uses
  # event dates, so the two descriptions of the initial risk set must agree.
  for i in eachindex(starting_states)
    initial = starting_states[i]
    infected, removed = e.infection[i], e.removal[i]
    valid = if initial == State_S
      (isnan(infected) && isnan(removed)) ||
        (isfinite(infected) && (isnan(removed) || (isfinite(removed) && infected <= removed)))
    elseif initial == State_I
      infected == -Inf && (isnan(removed) || isfinite(removed))
    else
      initial == State_R && infected == removed == -Inf
    end
    valid || throw(ArgumentError("SIR event dates do not match starting state for individual $i"))
  end
  return (findall(isfinite, e.infection), shuffle!(rng, findall(isfinite, e.removal)))
end

# Use only the fixed rates and parents to form the groups. Choosing them
# by current gaps or slack would also change the reverse proposal.
function _infection_groups(infections, events, network, children, rates, threshold)
  groups = [[i] for i in infections]
  isfinite(threshold) || return groups
  for id in infections
    source = _source(id, network)
    if source !== nothing && isfinite(events.infection[source]) &&
       rates.pair[source, id] >= threshold
      continue
    end
    group = [id]
    k = 1
    while k <= length(group)
      parent = group[k]
      for child in children[parent]
        rates.pair[parent, child] >= threshold && push!(group, child)
      end
      k += 1
    end
    length(group) > 1 && push!(groups, group)
  end
  return groups
end

function _displace!(e, line, id::Int, shift)
  t = e.removal[id]
  x = t + shift
  # Do not round a continuous draw onto a parent or observation boundary.
  t + line.lower < x < t + line.upper && x != t || return false
  e.removal[id] = x
  return true
end
function _displace!(e, line, group, shift)
  lo, hi = Inf, -Inf
  for (j, id) in enumerate(group)
    t = e.infection[id]
    x = t + shift
    t + line.lower < x < t + line.upper && x != t || return false
    residual = _shift_residual(t, shift, x)
    lo, hi = min(lo, residual), max(hi, residual)
    # The conditional holds each internal gap fixed. At very large offsets
    # rounding can change a gap appreciably, even without creating a tie.
    for k in 1:j-1
      other = e.infection[group[k]]
      isapprox(x - (other + shift), t - other) || return false
    end
  end
  _small_shift_error(lo, hi, line.translation_rate) || return false
  for id in group
    e.infection[id] += shift
  end
  return true
end

# Each Gibbs update is reversible for the parent-conditioned epidemic
# density. The order within a batch is uniform, so each composition and
# its reverse are equally likely. Only the sequence factor remains in MH.
function _sir_batch!(rng, s, w, rates, children, line, steps, stats, width=Inf)
  isempty(steps) && return
  m = w.model
  e = copy(s.events)
  changes = 0
  for step in steps
    if isfinite(width) && !(step isa Int)
      # In displacement coordinates the current time is zero. Conditional
      # on a uniform anchor, both directions use the very same interval.
      left = -rand(rng) * width
      _sir_line!(line, rates, e, m.event_extents, m.event_observations, s.network,
                 children, step, (left, left + width))
    else
      _sir_line!(line, rates, e, m.event_extents, m.event_observations, s.network, children, step)
    end
    shift = _sir_displacement(rng, line)
    changes += _displace!(e, line, step, shift)
    stats.draws += 1
    if s.substitution === nothing
      push!(stats.sizes, step isa Int ? 1 : length(step))
    end
  end
  if s.substitution !== nothing
    # Count distinct timestamps in a batch, even for overlapping moves.
    if first(steps) isa Int
      push!(stats.sizes, length(steps))
    else
      fill!(line.moving, false)
      for step in steps, i in step
        line.moving[i] = true
      end
      push!(stats.sizes, count(line.moving))
    end
  end
  changes == 0 && return
  if s.substitution !== nothing && !_same_tree_dates(s.events, e)
    stats.proposals += 1
    seq = _sequence_score(m, e, s.network, s.substitution, stats)
    if !isfinite(seq)
      stats.support_failures += 1
      return
    end
    log(rand(rng)) <= seq - s.sequence || return
    stats.accepted += 1
    s.sequence = seq
  end
  stats.changes += changes
  s.events = e
end

# A date exchange can reverse a high-rate pair. Select the pair independently
# of both the current network and the order of the two infections. Filtering
# on realized parent edges would alter the reverse transition probability.
function _swap_pairs(m, infections, rates, threshold)
  candidates = Tuple{Int,Int}[]
  reports = m.event_observations.infection
  lo, hi = m.event_extents.infection
  for a in eachindex(infections), b in 1:a-1
    i, j = infections[a], infections[b]
    abs(reports[i] - reports[j]) < hi - lo || continue
    min(rates.pair[i,j], rates.pair[j,i]) >= threshold && push!(candidates, (j,i))
  end
  return candidates
end

function _swap_infections!(rng, s, w, i, j, stats)
  m = w.model
  obs = m.event_observations.infection
  lo, hi = m.event_extents.infection
  a, b = s.events.infection[i], s.events.infection[j]
  stats.proposals += 1
  push!(stats.sizes, 2)
  if !(obs[i] - hi <= b <= obs[i] - lo && b <= _until_time(s.events.removal[i]) &&
       obs[j] - hi <= a <= obs[j] - lo && a <= _until_time(s.events.removal[j]))
    stats.support_failures += 1
    return false
  end
  candidate = copy(s.events)
  candidate.infection[i], candidate.infection[j] = b, a
  ll, _, _ = _replay!(w, s.risk, candidate, stats)
  if !isfinite(ll)
    stats.support_failures += 1
    return false
  end
  # The exchange is its own inverse. Integrate out all parents here.
  # _network! must follow immediately to restore the joint draw. A rejected
  # replay leaves rates_current false so the redraw uses the original dates.
  score = ll + logprior(s.risk, m.risk_priors)
  log(rand(rng)) <= score - s.epidemic || return false
  s.events, s.epidemic = candidate, score
  w.rates_current = true
  stats.accepted += 1
  stats.changes += a != b
  return true
end

function _events!(rng, s, w, move::SIRTimeGibbs, network, plan, stats)
  infections, removals = plan
  isempty(infections) && isempty(removals) && return
  m = w.model
  rates = _sir_rates(m.risk_functions, s.risk, m.population, s.events, w.cache)
  children = _children(s.network)
  line = _SIRLine(individuals(s.events))
  groups = _infection_groups(infections, s.events, s.network, children, rates, move.link_rate)
  shuffle!(rng, groups)
  _sir_batch!(rng, s, w, rates, children, line, removals, stats.events)
  before = stats.events.proposals, stats.events.accepted
  n = length(groups)
  batches = s.substitution === nothing ? min(n, 1) : min(n, move.sequence_batches)
  for i in 1:batches
    steps = view(groups, _event_batch(n, batches, i))
    _sir_batch!(rng, s, w, rates, children, line, steps, stats.events, move.infection_window)
  end
  stats.events.info = (group_draws=length(groups) - length(infections),
                       infection_proposals=stats.events.proposals - before[1],
                       infection_accepted=stats.events.accepted - before[2])
  if move.reversals > 0
    _sir_reversals!(rng, s, m, rates, infections, move.reversals, stats.events)
  end
  if move.shift
    bound = sum(rates.sparks) + sum(rates.removal) + sum(rates.pair)
    _common_shift!(rng, s, w.model, stats.events, bound)
  end

  # Jump terms cancel in the conditional, but the marginal likelihood
  # and the individual parent probabilities have both changed. Rebuild
  # them once for the accepted history, even after a rejected last batch.
  ll, tr, ids = _replay!(w, s.risk, s.events, stats.events)
  s.epidemic = ll + logprior(s.risk, m.risk_priors)
  s.terms = _parent_terms(m, s.network, tr, ids)
  isfinite(s.epidemic + sum(s.terms)) || error("SIR update left the joint support")
  w.rates_current = true
  if isfinite(move.swap_rate)
    candidates = _swap_pairs(m, infections, rates, move.swap_rate)
    pair = isempty(candidates) ? (0, 0) : rand(rng, candidates)
    accepted = !isempty(candidates) && _swap_infections!(rng, s, w, pair..., stats.events)
    stats.events.info = merge(stats.events.info, (swap_candidates=length(candidates),
      swap_i=pair[1], swap_j=pair[2], swap_accepted=accepted))
  end
end
