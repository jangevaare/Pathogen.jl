function _check_network_prior(prior, n)
  prior === nothing && return
  individuals(prior) == n || throw(DimensionMismatch("Network prior size differs from roster"))
  for a in (prior.external, prior.internal)
    all(x -> isfinite(x) && x >= 0, a) || throw(ArgumentError("Invalid source weights"))
  end
end

# Add the logarithms before normalizing. A positive rate and prior can
# each be representable even when their product underflows or overflows.
function _origin_log!(logs, origin, rate, weight)
  if rate > 0 && weight > 0
    push!(logs, origin => log(rate) + log(weight))
  end
  return logs
end

function _normalize_origins!(logs)
  isempty(logs) && return logs
  peak = maximum(last, logs)
  normalizer = log(sum(exp(x - peak) for (_, x) in logs))
  for k in eachindex(logs)
    source, value = logs[k]
    logs[k] = source => (value - peak) - normalizer
  end
  return logs
end

function _draw_origin(rng, logs)
  u = rand(rng)
  fallback = first(logs)
  for option in logs
    mass = exp(last(option))
    iszero(mass) && continue
    fallback = option
    u -= mass
    u < 0 && return option
  end
  # Rounding can put u just above the cumulative sum. Trailing
  # assignments may have zero probability under the sequences.
  return fallback
end

function _course_origins(tr, prior, id)
  logs = Pair{Int,Float64}[]
  _origin_log!(logs, 0, tr.external[id], prior.external[id])
  for source in 1:individuals(tr)
    _origin_log!(logs, source, tr.internal[source, id], prior.internal[source, id])
  end
  return _normalize_origins!(logs)
end

function _course_source_log(tr, ::Nothing, source, id)
  # Without extra weights the epidemic sum already supplies a finite
  # normalizer and the selected rate can be read directly.
  rate = source == 0 ? tr.external[id] : tr.internal[source, id]
  total = sum(tr, id)
  return rate > 0 && isfinite(total) && total > 0 ? log(rate) - log(total) : -Inf
end

function _course_source_log(tr, prior, source, id)
  for (j, logprob) in _course_origins(tr, prior, id)
    j == source && return logprob
  end
  return -Inf
end

_has_network_support(::Nothing, ::Nothing, ::Nothing) = true

function _has_network_support(tr::TransmissionRates, prior, transmissions)
  prior === nothing && return true
  for i in transmissions
    tr.external[i] > 0 && prior.external[i] > 0 && continue
    any(j -> tr.internal[j,i] > 0 && prior.internal[j,i] > 0, 1:individuals(tr)) || return false
  end
  return true
end

function _network_logprobabilities(network::TransmissionNetwork, tr::TransmissionRates,
                                   prior, transmissions, starting_states)
  n = individuals(tr)
  length(starting_states) == individuals(network) == n ||
    throw(DimensionMismatch("Network, rates and initial states must have equal lengths"))
  terms = zeros(n)
  occurred = falses(n)
  occurred[transmissions] .= true
  for id in 1:n
    source = 0
    incoming = Int(network.external[id])
    for k in nzrange(network.internal, id)
      if nonzeros(network.internal)[k]
        incoming += 1
        source = rowvals(network.internal)[k]
      end
    end
    if !occurred[id]
      expected_external = starting_states[id] != State_S
      if incoming != Int(expected_external) || network.external[id] != expected_external
        terms[id] = -Inf
      end
      continue
    end
    if incoming != 1 || starting_states[id] != State_S
      terms[id] = -Inf
      continue
    end
    terms[id] = _course_source_log(tr, prior, source, id)
  end
  return terms
end

# Redrawn parents are proposed from their source distribution. Their target
# probabilities cancel against that proposal ratio; other recipients still count.
function _retained_network_logratio(proposed, current, redrawn)
  skipped = falses(length(current))
  skipped[redrawn] .= true
  delta = 0.0
  for id in eachindex(current)
    skipped[id] || (delta += proposed[id] - current[id])
  end
  return delta
end
