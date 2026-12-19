# Constraints on other people only restrict the histories held fixed here.
function _conditional_status_issue(problem, i)
  m = problem.model
  i in problem.hidden || return "Choose a hidden individual for conditional status"
  m.conditioning === :fixed || return "Conditional status requires fixed follow-up"
  m isa EpidemicModel{PhyloILM} && return "Conditional status does not support genetic evidence"
  m.tnprior === nothing || return "Conditional status does not support transmission network priors"
  problem.nmax == typemax(Int) || return "Conditional status does not support a finite event limit"
  any(e -> e.individual == i, problem.constraints) &&
    return "Conditional status does not support event bounds on the selected person"
  all(law isa VisitSchedule for (law, _) in _observations(problem.law, problem.data)) ||
    return "Conditional status only supports visit observations"
  return nothing
end

_conditional_status_support(fit::MCMC, i::Integer) = false
_conditional_status_support(fit::MCMC{DiseaseGraph}, i::Integer) =
  _conditional_status_issue(fit.problem, i) === nothing

# Column generators act on forward messages. Until the query time, the
# second copy of each state records that an acquisition has occurred.
function _status_edges!(matrix, graph, indices, rates, tagged, weight, add)
  n = length(graph.states)
  for (k, edge) in enumerate(graph.transitions)
    rate = rates[k]
    iszero(rate) && continue
    from, to = indices[edge.from], indices[edge.to]
    first_to = tagged && edge.acquisition ? to + n : to
    value = weight(rate)
    matrix[first_to, from] = add(matrix[first_to, from], value)
    if tagged
      matrix[to+n, from+n] = add(matrix[to+n, from+n], value)
    end
  end
  return matrix
end

function _status_logproduct(a, b)
  result = fill(-Inf, size(a, 1), size(b, 2))
  for j in axes(b, 2), k in axes(a, 2)
    b[k, j] == -Inf && continue
    for i in axes(a, 1)
      result[i, j] = _report_logadd(result[i, j], a[i, k] + b[k, j])
    end
  end
  return result
end

# Evaluate an entrywise nonnegative Taylor series when a short-step
# transition may itself be too small for an ordinary matrix exponential.
# Each walk consists of a simple path of at most dim - 1 edges and extra
# edges. The column sums are at most one, so after allowing 20 extra
# edges the relative remainder from their factorial weights is negligible.
function _status_rare_transfer(graph, indices, rates, exits, other, h, peak, tagged)
  dim = length(exits) * (tagged ? 2 : 1)
  kernel = fill(-Inf, dim, dim)
  # Add peak times the identity to make a nonnegative matrix. Its scalar
  # exponential cancels in all conditional probabilities.
  for j in 1:dim
    s = mod1(j, length(exits))
    kernel[j, j] = log(max(0.0, 2 * (peak * h) - exits[s] * h - other[s] * h))
  end
  _status_edges!(kernel, graph, indices, rates, tagged, r -> log(r) + log(h), _report_logadd)
  result = copy(kernel)
  for j in 1:dim
    result[j, j] = _report_logadd(0.0, kernel[j, j])
  end
  term = kernel
  for k in 2:(dim+19)
    term = _status_logproduct(kernel, term) .- log(k)
    result .= _report_logadd.(result, term)
  end
  return result
end

function _status_transfer(graph, indices, rates, exits, other, gap, tagged)
  dim = length(exits) * (tagged ? 2 : 1)
  peak = max(maximum(exits), maximum(other))
  logspan = log2(peak) + log2(gap)
  squares = logspan > 0 ? ceil(Int, logspan) : 0
  h = ldexp(gap, -squares)
  # Leave room for the smallest product along a simple path and its
  # factorial. Use logs if that product could approach underflow.
  floor = -600 / dim + log(dim)
  use_logs = any(r -> r > 0 && log(r) + log(h) < floor, rates)
  if use_logs
    # The two exit terms each have mass at most one. Halve the step
    # if needed to bound the nonnegative kernel's column sums by one.
    if peak * h > 0.5
      h /= 2
      squares += 1
    end
    logkernel = _status_rare_transfer(graph, indices, rates, exits, other, h, peak, tagged)
  else
    generator = zeros(dim, dim)
    for j in 1:dim
      s = mod1(j, length(exits))
      generator[j, j] = -(exits[s] * h + other[s] * h)
    end
    _status_edges!(generator, graph, indices, rates, tagged, r -> r * h, +)
    logkernel = log.(max.(exp(generator), 0.0))
  end
  # Repeated squaring preserves the full interval without allowing a
  # long gap or a strongly disfavored state to underflow.
  for _ in 1:squares
    logkernel = _status_logproduct(logkernel, logkernel)
    logkernel .-= maximum(logkernel)
  end
  return logkernel
end

function _status_message(transfer, weights)
  next = fill(-Inf, size(transfer, 1))
  for j in eachindex(weights)
    weights[j] == -Inf && continue
    for i in eachindex(next)
      next[i] = _report_logadd(next[i], transfer[i, j] + weights[j])
    end
  end
  top = maximum(next)
  isfinite(top) || throw(ArgumentError("The conditioned paths and visits have no support"))
  return next .- top
end

function _status_evidence!(transfer, evidence)
  n = length(evidence)
  for j in axes(transfer, 2), i in axes(transfer, 1)
    transfer[i, j] += evidence[mod1(i, n)]
  end
end

function _conditional_status(problem, draw, i, time)
  m, h = problem.model, draw.history
  p = _fit_parameters(problem, draw)
  _check_history(m, h)
  g = m.graph
  a, b = _time_key.(m.window)
  time = _time_key(Float64(time))
  indices = Dict(s => j for (j, s) in enumerate(g.states))
  work = LikelihoodWorkspace(m)
  n = length(g.states)
  visits = _path_visits(problem, p, i)
  others = Dict{Float64,Event}()
  for e in h
    e.individual == i && continue
    t = _time_key(e.time)
    haskey(others, t) && throw(ArgumentError("Conditional status requires distinct times for the other paths' jumps"))
    others[t] = e
  end
  bounds = sort!(unique!(Float64[time; b; m.changes; collect(keys(visits)); collect(keys(others))]))

  alpha = fill(-Inf, 2n)
  initial = indices[h.initial[i]]
  at_start = get(visits, a, nothing)
  at_start === nothing || isfinite(at_start[initial]) ||
    throw(ArgumentError("The conditioned paths and visits have no support"))
  alpha[initial] = 0.0
  suffix = Matrix{Float64}[]
  period, lo = 1, a
  for hi in bounds
    hi == a && continue
    tagged = hi <= time
    rates, exits, other = _trajectory_rates!(work, m, p, i, period, true)
    transfer = _status_transfer(g, indices, rates, exits, other, hi-lo, tagged)
    _next_change(m, period) == hi && (period += 1)
    e = get(others, hi, nothing)
    if e !== nothing
      _status_evidence!(transfer, log.(_trajectory_jump!(work, m, p, i, period, e)))
      work.states[e.individual] = transition(g, e.transition).to
    end
    visit = get(visits, hi, nothing)
    visit === nothing || _status_evidence!(transfer, visit)
    if tagged
      alpha = _status_message(transfer, alpha)
    else
      push!(suffix, transfer)
    end
    lo = hi
  end
  beta = zeros(n)
  for transfer in Iterators.reverse(suffix)
    beta = _status_message(transpose(transfer), beta)
  end
  alpha .+= [beta; beta]
  top = maximum(alpha)
  isfinite(top) || throw(ArgumentError("The conditioned paths and visits have no support"))
  mass = exp.(alpha .- top)
  mass ./= sum(mass)
  state_mass = mass[1:n] .+ mass[n+1:2n]
  return (ever=sum(view(mass, n+1:2n)),
          infectious=sum(state_mass[[s in g.infectious for s in g.states]]),
          states=Dict(s => state_mass[j] for (j, s) in enumerate(g.states)))
end

function _check_conditional_status(fit, i, time)
  issue = _conditional_status_issue(fit.problem, i)
  issue === nothing || throw(ArgumentError(issue))
  _check_time(fit.problem.model, time, :right)
end

"""
    conditional_status(fit, draw, person, time=stop)
    conditional_status(fit, person, time=stop; burnin=1, thin=1)

Integrate one hidden person's path, conditional on a saved draw's parameters
and all other people's paths. Return `ever`, the probability of an
acquisition in `(start, time]`, `infectious`, the probability of an infectious
state at `time`, and `states`, probabilities keyed by state name. An episode
present at entry contributes to the state probabilities. Only a subsequent
acquisition counts toward `ever`. Observations throughout follow-up inform
all three probabilities.

Supports fixed follow-up graph ILM and TNILM fits with visit observations or
no observation law. For TNILM the calculation averages over all source links.
The selected path must have unrestricted event counts and dates. Genetic
evidence, transmission network priors and tied jumps among the other paths
are unsupported.

Omit `draw` to average these probabilities over the retained draws of all
chains. Use `burnin` and `thin` as in [`history_draws`](@ref).
"""
function conditional_status(fit::MCMC{DiseaseGraph}, draw::HistoryDraw, i::Integer,
                            time::Real=last(fit.problem.model.window))
  _check_conditional_status(fit, i, time)
  return _conditional_status(fit.problem, draw, i, time)
end

function conditional_status(fit::MCMC{DiseaseGraph}, i::Integer, time::Real=last(fit.problem.model.window);
                            burnin::Integer=1, thin::Integer=1)
  _check_conditional_status(fit, i, time)
  states = Dict(s => 0.0 for s in fit.problem.model.graph.states)
  ever, infectious, count = 0.0, 0.0, 0
  for (_, _, draw) in _retained(fit, burnin, thin)
    status = _conditional_status(fit.problem, draw, i, time)
    ever += status.ever
    infectious += status.infectious
    for (state, value) in status.states
      states[state] += value
    end
    count += 1
  end
  for state in keys(states)
    states[state] /= count
  end
  return (ever=ever/count, infectious=infectious/count, states=states)
end
