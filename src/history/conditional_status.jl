# Constraints on other people only restrict the histories held fixed here.
function _conditional_status_issue(problem, i)
  m = problem.model
  i in problem.hidden || return "Choose a hidden individual for conditional status"
  m.conditioning === :fixed || return "Conditional status requires fixed follow-up"
  m isa EpidemicModel{PhyloILM} && return "Conditional status does not support genetic evidence"
  m.tnprior === nothing || return "Conditional status does not support transmission network priors"
  problem.nmax == typemax(Int) || return "Conditional status does not support a finite event limit"
  if _has_constraint(problem.constraints,i)
    _si_status_roster(problem) && _si_status_window(problem.constraints,i) && return nothing
    return "Conditional status needs a free path or one bounded SI acquisition on a complete case roster"
  end
  all(law isa VisitSchedule for (law, _) in _observations(problem.law, problem.data)) ||
    return "Conditional status only supports visit observations"
  return nothing
end

_conditional_status_support(fit::MCMC, i::Integer) =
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

function _status_logproduct(a::AbstractMatrix{T}, b) where T
  result = fill(T(-Inf), size(a, 1), size(b, 2))
  for j in axes(b, 2), k in axes(a, 2)
    b[k, j] == -Inf && continue
    for i in axes(a, 1)
      result[i, j] = _report_logadd(result[i, j], a[i, k] + b[k, j])
    end
  end
  return result
end

# The shift makes the Taylor series nonnegative. Its scalar exponential
# cancels from all conditional probabilities. Each walk consists of a
# simple path of at most dim - 1 edges and additional edges. With column
# sums at most one, the factorial tail for the additional edges controls
# relative error even in entries reached by very rare paths. Allow more
# terms in wide arithmetic before the error is amplified by squaring.
function _status_kernel(graph, indices, rates, exits, other, h::T, peak, tagged, logs) where T
  dim = length(exits) * (tagged ? 2 : 1)
  kernel = fill(logs ? T(-Inf) : zero(T), dim, dim)
  for j in 1:dim
    s = mod1(j, length(exits))
    stay = max(zero(T), 2 * (peak * h) - exits[s] * h - other[s] * h)
    kernel[j, j] = logs ? log(stay) : stay
  end
  if logs
    return _status_edges!(kernel, graph, indices, rates, tagged, r -> log(r) + log(h), _report_logadd)
  end
  return _status_edges!(kernel, graph, indices, rates, tagged, r -> r * h, +)
end

function _status_rare_transfer(kernel::Matrix{T}) where T
  dim = size(kernel,1)
  result = copy(kernel)
  for j in 1:dim
    result[j, j] = _report_logadd(zero(T), kernel[j, j])
  end
  term = kernel
  extra = T === Float64 ? 20 : 20 + cld(precision(T), 4)
  for k in 2:(dim-1+extra)
    term = _status_logproduct(kernel, term) .- log(T(k))
    result .= _report_logadd.(result, term)
  end
  return result
end

# On the small generators used for SI, SIR and their tagged states,
# combine multiplication and the Horner step without a BLAS call.
function _status_horner!(temp, kernel, result, k, ::Val{N}) where N
  @inbounds for j in 1:N, i in 1:N
    x = 0.0
    for l in 1:N
      x = muladd(kernel[i,l],result[l,j],x)
    end
    temp[i,j] = kernel[i,j] + x/k
  end
end

function _status_horner!(temp, kernel, result, k, ::Nothing)
  mul!(temp, kernel, result)
  @. temp = kernel + temp/k
end

# A normwise accurate matrix exponential can lose most of the relative
# accuracy of an individual entry. A later perfect test can condition
# on just that entry. Use the same positive series in ordinary arithmetic
# with Horner evaluation and two reusable matrices.
function _status_dense_transfer(kernel)
  dim = size(kernel,1)
  return _status_series(kernel, dim in 2:4 ? Val(dim) : nothing)
end

function _status_series(kernel, small)
  dim = size(kernel,1)
  result = copy(kernel)
  temp = similar(kernel)
  for k in (dim-1+20):-1:2
    _status_horner!(temp, kernel, result, k, small)
    result, temp = temp, result
  end
  for j in 1:dim
    result[j,j] += 1.0
  end
  return map!(log,result,result)
end

# A path can accumulate a large cost that later cancels in a probability
# ratio. Widen before either rounding its generator or adding its messages.
struct _StatusWiden <: Exception end

# Keep fractional bits in uncentered weights and reserve extra headroom
# for products, sums, and repeated squaring in the wide calculation.
function _status_check_scale(x::Float64)
  abs(x) <= 2.0^16 || throw(_StatusWiden())
end

function _status_check_scale(x::BigFloat)
  abs(x) <= ldexp(one(x), precision(x)-80) ||
    throw(ArgumentError("Conditional status exceeds the supported rate and time scale"))
end

function _status_rates!(work, m, p, i, period, gap::Float64)
  return _trajectory_rates!(work, m, p, i, period, true; duration=gap)
end

# Preserve the original terms before subtracting the common survival
# cost. Widening an already rounded difference would lose that detail.
function _status_rates!(work, m, p, i, period, gap::BigFloat)
  states, g = work.states, m.graph
  rates = zeros(BigFloat, length(g.transitions))
  exits = zeros(BigFloat, length(g.states))
  for (s, state) in enumerate(g.states)
    states[i] = state
    for k in g.outgoing[state]
      r = getproperty(m.rates, g.transitions[k].name)
      rates[k] = BigFloat(_add_exit(zero(_ExactRate), m, p, states, period, r, i, 1.0))
      exits[s] += rates[k]
    end
  end
  table = _configure!(work.updates, m)
  reverse = table === nothing ? nothing : table.reverse
  totals = _trajectory_exits!(states, m, p, i, period, reverse, zero(_ExactRate))
  return rates, exits, BigFloat.(_relative_exits(totals))
end

function _status_transfer(graph, indices, rates, exits, other, gap::T, tagged) where T
  dim = length(exits) * (tagged ? 2 : 1)
  peak = max(maximum(exits), maximum(other))
  _status_check_scale(peak * gap)
  logspan = log2(peak) + log2(gap)
  squares = logspan > 0 ? ceil(Int, logspan) : 0
  h = ldexp(gap, -squares)
  # Each exit term has mass at most one. Halve the step if needed
  # to bound the nonnegative kernel's column sums by one.
  if peak * h > 0.5
    h /= 2
    squares += 1
  end
  # Leave room for the smallest product along a simple path and its
  # factorial. Use logs if that product could approach underflow.
  floor = -600 / dim + log(dim)
  logh = log(h)
  use_logs = T !== Float64 || any(r -> r > 0 && log(r) + logh < floor, rates)
  kernel = _status_kernel(graph, indices, rates, exits, other, h, peak, tagged, use_logs)
  logkernel = use_logs ? _status_rare_transfer(kernel) : _status_dense_transfer(kernel)
  # Repeated squaring preserves the full interval without allowing a
  # long gap or a strongly disfavored state to underflow.
  for _ in 1:squares
    logkernel = _status_logproduct(logkernel, logkernel)
    logkernel .-= maximum(logkernel)
  end
  return logkernel
end

function _status_message(transfer::AbstractMatrix{T}, weights) where T
  next = fill(T(-Inf), size(transfer, 1))
  for j in eachindex(weights)
    weights[j] == -Inf && continue
    for i in eachindex(next)
      next[i] = _report_logadd(next[i], transfer[i, j] + weights[j])
    end
  end
  return next
end

function _status_normalize!(message)
  top = maximum(message)
  isfinite(top) || throw(ArgumentError("The conditioned paths and visits have no support"))
  for j in eachindex(message)
    message[j] -= top
    isfinite(message[j]) && _status_check_scale(message[j])
  end
  return message
end

function _status_evidence!(message, evidence)
  for j in eachindex(message)
    message[j] += evidence[mod1(j, length(evidence))]
  end
end

function _status_visit_indices(observations, i)
  visits = Dict{Float64,Vector{Tuple{Int,Int}}}()
  for (k, component) in enumerate(observations), row in get(component.rows, i, ())
    t = _time_key(component.law.visits[row][2])
    push!(get!(Vector{Tuple{Int,Int}}, visits, t), (k, row))
  end
  return visits
end

function _status_visits!(message::AbstractVector{T}, graph, observations, rows, p) where T
  n = length(graph.states)
  for (k, row) in rows
    component = observations[k]
    for (j, state) in enumerate(graph.states)
      weight = _visit_logprob(component.law, component.data, row, state, p)
      isfinite(weight) && _status_check_scale(T(weight))
      for index in j:n:length(message)
        message[index] += weight
      end
    end
  end
end

function _status_boundary!(message, work, m, p, i, period, event, observations, rows)
  if event !== nothing
    _status_evidence!(message, log.(_trajectory_jump!(work, m, p, i, period, event)))
  end
  _status_visits!(message, m.graph, observations, rows, p)
end

function _conditional_status(problem, draw, i, time)
  # A query can lie strictly between two adjacent Float64 event times.
  time == Float64(time) || return _conditional_status(problem, draw, i, time, BigFloat)
  try
    return _conditional_status(problem, draw, i, time, Float64)
  catch err
    err isa _StatusWiden || rethrow()
  end
  return _conditional_status(problem, draw, i, time, BigFloat)
end

function _conditional_status(problem, draw, i, time, ::Type{T}) where T
  m, h = problem.model, draw.history
  p = _fit_parameters(problem, draw)
  _check_history(m, h)
  g = m.graph
  a, b = _time_key.(m.window)
  time = _time_key(convert(T,time))
  indices = g.state_index
  work = LikelihoodWorkspace(m)
  n = length(g.states)
  observations = problem.observation_index
  visits = _status_visit_indices(observations, i)
  others = sizehint!(Dict{Float64,Event}(), length(h))
  for e in h
    e.individual == i && continue
    t = _time_key(e.time)
    haskey(others, t) && throw(ArgumentError("Conditional status requires distinct times for the other paths' jumps"))
    others[t] = e
  end
  bounds = sort!(unique!(T[a; time; b; m.changes; collect(keys(visits)); collect(keys(others))]))
  query = searchsortedfirst(bounds, time)

  alpha = fill(T(-Inf), 2n)
  alpha[indices[h.initial[i]]] = zero(T)
  _status_visits!(alpha, g, observations, get(visits, a, ()), p)
  _status_normalize!(alpha)
  for k in 2:query
    lo, hi = bounds[k-1], bounds[k]
    gap = hi - lo
    rates, exits, other = _status_rates!(work, m, p, i, _period(m, lo), gap)
    transfer = _status_transfer(g, indices, rates, exits, other, gap, true)
    alpha = _status_message(transfer, alpha)
    e = get(others, hi, nothing)
    _status_boundary!(alpha, work, m, p, i, _period(m, hi), e, observations, get(visits, hi, ()))
    _status_normalize!(alpha)
    e === nothing || (work.states[e.individual] = transition(g, e.transition).to)
  end

  # Advance the fixed roster to the end, then undo each jump before
  # evaluating its boundary factor and the preceding interval. Retain
  # only the current backward message and one interval matrix. Visit
  # boundaries hold record indices, so neither sweep stores their weights.
  for k in (query+1):length(bounds)
    e = get(others, bounds[k], nothing)
    e === nothing || (work.states[e.individual] = transition(g, e.transition).to)
  end
  beta = zeros(T, n)
  for k in length(bounds):-1:(query+1)
    lo, hi = bounds[k-1], bounds[k]
    e = get(others, hi, nothing)
    e === nothing || (work.states[e.individual] = transition(g, e.transition).from)
    _status_boundary!(beta, work, m, p, i, _period(m, hi), e, observations, get(visits, hi, ()))
    gap = hi - lo
    rates, exits, other = _status_rates!(work, m, p, i, _period(m, lo), gap)
    transfer = _status_transfer(g, indices, rates, exits, other, gap, false)
    beta = _status_normalize!(_status_message(transpose(transfer), beta))
  end
  alpha .+= [beta; beta]
  _status_normalize!(alpha)
  mass = exp.(alpha)
  mass = Float64.(mass ./ sum(mass))
  state_mass = mass[1:n] .+ mass[n+1:2n]
  return (ever=sum(view(mass, n+1:2n)),
          infectious=sum(state_mass[[s in g.infectious for s in g.states]]),
          states=Dict(s => state_mass[j] for (j, s) in enumerate(g.states)))
end

_fixed_status(problem,i) = length(problem.hidden) == 1 &&
                           first(problem.hidden) == i && isempty(problem.priors)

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

This conditional expectation is an example of the estimation strategy
described by [Gelfand and Smith (1990)](https://doi.org/10.1080/01621459.1990.10476213).
See [Average over an uncertain answer](@ref) for epidemic examples.

Supports fixed follow-up graph ILM and TNILM fits with visit observations or
no observation law. For TNILM the calculation averages over all source links.
Normally the selected path has unrestricted event counts and dates.
A complete SI `CaseReports` roster can instead have one acquisition in a
nonzero time window for the selected person. This calculation integrates
over the date and all possible parents. It requires distinct dates,
separate local time-independent source rates, hard report bounds alone
and no fixed paths. Genetic evidence, transmission network priors and
tied jumps among the other paths are unsupported.

For unrestricted paths a nonnegative series retains paths that need
many jumps between visits, even when their probability is small. The
calculation widens arithmetic for large log weights and raises an error
if the rates and follow-up exceed its supported precision.

For an explicit `draw`, the other paths must support their own visits
and the estimated parameters must have prior support in this fit.
Omit `draw` to average these probabilities over the retained draws of all
chains. Use `burnin` and `thin` as in [`history_draws`](@ref).
"""
function conditional_status(fit::MCMC, draw::HistoryDraw, i::Integer,
                            time::Real=last(fit.problem.model.window))
  _check_conditional_status(fit, i, time)
  _allowed_path(fit.problem,draw.history) ||
    throw(ArgumentError("The supplied history conflicts with the fit's constraints or fixed paths"))
  # The conditional filter omits weights constant in the selected
  # path. A draw supplied from a different analysis could make one
  # of those weights zero, leaving no distribution to condition on.
  problem = fit.problem
  _check_history(problem.model, draw.history)
  p = _fit_parameters(problem, draw)
  isfinite(_parameter_prior(problem.model,p,problem.priors)) ||
    throw(ArgumentError("The draw's parameters lack support under this fit's priors"))
  for component in problem.observation_index
    for (k, (j, t)) in enumerate(component.law.visits)
      j == i && continue
      state = state_at(draw.history, j, t)
      isfinite(_visit_logprob(component.law, component.data, k, state, p)) ||
        throw(ArgumentError("The path for individual $j contradicts the visit at time $t"))
    end
  end
  if _si_status_roster(problem) && _si_status_window(problem.constraints,i)
    # A fixed jump outside the selected window can have zero hazard
    # under this fit even if the supplied draw came from a valid chain.
    m = problem.model
    isfinite(_path_logdensity!(LikelihoodWorkspace(m),m,draw.history,p)) ||
      throw(ArgumentError("The supplied case history lacks support under this fit"))
  end
  return _status_reader(problem)(draw,i,time)
end

function conditional_status(fit::MCMC, i::Integer, time::Real=last(fit.problem.model.window);
                            burnin::Integer=1, thin::Integer=1)
  _check_conditional_status(fit, i, time)
  states = Dict(s => 0.0 for s in fit.problem.model.graph.states)
  ever, infectious, count = 0.0, 0.0, 0
  read = _status_reader(fit.problem)
  for (_, _, draw) in _retained(fit, burnin, thin)
    status = read(draw,i,time)
    _fixed_status(fit.problem,i) && return status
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
