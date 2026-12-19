"""
    ConditionalPath([individual]; max_grid=100000)

Resample a complete trajectory by auxiliary uniformization. The proposal uses
the person's exposure, test results, pinned and bounded events, and both the
jump rates and waiting times of other people. Select a person uniformly from
the hidden roster, or supply a fixed hidden index. The continuous-time draw
can change the number of jumps. Other evidence, including delayed reports
and sequence data, can require a Metropolis correction.

The safety limit `max_grid` counts both fixed boundaries and auxiliary
points during one update. Exceeding it stops the calculation with an
error. It does not restrict the target or reject a long path as evidence.
"""
struct ConditionalPath
  individual::Int
  max_grid::Int
  function ConditionalPath(individual::Integer=0; max_grid::Integer=100000)
    individual >= 0 || throw(ArgumentError("Use a positive individual index or omit it"))
    max_grid > 0 || throw(ArgumentError("Use a positive max_grid"))
    return new(individual, max_grid)
  end
end

# A count is capped after the last required occurrence of a set of marks.
# Only combinations reached in the forward pass take up space.
struct _PathRequirement
  marks::BitSet
  windows::Dict{Int,Tuple{Float64,Float64}}
  last::Int
end

function _path_requirements(problem, i)
  graph = problem.model.graph
  windows = Dict{Int,Dict{Int,Tuple{Float64,Float64}}}()
  for e in problem.constraints
    e.individual == i || continue
    k = graph.index[e.transition]
    get!(Dict{Int,Tuple{Float64,Float64}}, windows, k)[e.occurrence] = (e.lower, e.upper)
  end
  return [_PathRequirement(BitSet([k]), windows[k], maximum(keys(windows[k])))
          for k in sort!(collect(keys(windows)))]
end

function _path_visits(problem, p, i; fixed_only=false)
  states = problem.model.graph.states
  visits = Dict{Float64,Vector{Float64}}()
  for (law, data) in _observations(problem.law, problem.data)
    law isa VisitSchedule || continue
    if fixed_only && !(law.sensitivity isa Real && law.specificity isa Real &&
                       law.missed isa Union{Real,AbstractVector{Bool}})
      continue
    end
    for (k, (person, time)) in enumerate(law.visits)
      person == i || continue
      emission = get!(() -> zeros(length(states)), visits, _time_key(time))
      for (s, state) in enumerate(states)
        emission[s] += _visit_logprob(law, data, k, state, p)
      end
    end
  end
  return visits
end

function _sample_emissions(problem, i, visits)
  m = problem.model
  genetics = m.genetics
  if genetics !== nothing && genetics.root !== :legacy
    mask = [s in m.graph.episode_states ? 0.0 : -Inf for s in m.graph.states]
    for sample in genetics.samples
      sample.individual == i || continue
      time = _time_key(sample.time)
      visits[time] = haskey(visits, time) ? visits[time] .+ mask : copy(mask)
    end
  end
  return visits
end

struct _PathKernel
  # Each entry retains its transition mark, even with identical endpoints.
  edges::Vector{Vector{Tuple{Int,Float64}}}
  hold::Vector{Float64}
end

struct _PathStep
  time::Float64
  gap::Float64
  other_exit::Vector{Float64}
  kernel::_PathKernel
  emission::Vector{Float64}
  pinned::Bool
end

# For a state-local model, only new exposure from the focal person
# changes the waiting law for the rest of the roster. Accumulate this
# directly. Subtracting two population totals could erase it completely.
function _outgoing(total, row, m, p, states, period, i, k, r)
  r isa SourceRates || return total
  from = m.graph.transitions[k].from
  for j in _recipients(row, states, i)
    j != i && states[j] === from || continue
    total = _add_rate(total, _pair_rate(r.pair, p, m.population, j, i, states, period))
  end
  return total
end

# Remove common survival costs before rounding to a single Float64.
# Different infectious stages may share some very large pair rates.
function _relative_exits!(other_exit, totals)
  smallest = first(totals)
  for total in totals
    _log_difference(total, smallest) < 0 && (smallest = total)
  end
  for s in eachindex(totals)
    other_exit[s] = _checked_rate(_log_difference(totals[s], smallest))
  end
  return other_exit
end

function _focal_rates!(states, m, p, i, period, reverse)
  graph = m.graph
  rates = zeros(length(graph.transitions))
  other_exit = zeros(length(graph.states))
  exit = similar(other_exit)
  totals = reverse === nothing ? nothing : fill(_RateSum(), length(other_exit))
  for (s, state) in enumerate(graph.states)
    states[i] = state
    focal = 0.0
    for k in graph.outgoing[state]
      r = getproperty(m.rates, graph.transitions[k].name)
      rates[k] = _hazard(r, m, p, i, states, period, nothing, nothing)
      focal += rates[k]
    end
    exit[s] = _checked_rate(focal)
    if reverse !== nothing && state in graph.infectious
      for (k, r) in enumerate(values(m.rates))
        totals[s] = _outgoing(totals[s], reverse[k], m, p, states, period, i, k, r)
      end
    end
  end
  totals === nothing || _relative_exits!(other_exit, totals)
  return rates, exit, other_exit
end

function _trajectory_rates!(work, m, p, i, period, include_others; check_difference=nothing)
  if !include_others
    return _focal_rates!(work.states, m, p, i, period, nothing)
  end
  table = _configure!(work.updates, m)
  if table !== nothing
    return _focal_rates!(work.states, m, p, i, period, table.reverse)
  end
  # A callback may read the whole roster. Remove the common part of
  # each bystander's exit before summing. One large unrelated hazard
  # must not erase the survival cost of a different person's exposure.
  states = work.states
  rates, exit, other_exit = _focal_rates!(states, m, p, i, period, nothing)
  totals = fill(_RateSum(), length(other_exit))
  exits = similar(totals)
  for (k, r) in enumerate(values(m.rates))
    from = m.graph.transitions[k].from
    for j in eachindex(states)
      j != i && states[j] === from || continue
      for (s, state) in enumerate(m.graph.states)
        states[i] = state
        exits[s] = _add_exit(_RateSum(), m, p, states, period, r, j, 1.0)
      end
      for s in eachindex(totals)
        difference = _log_difference(exits[s], first(exits))
        check_difference === nothing || check_difference(difference)
        totals[s] = _add_rate(totals[s], difference)
      end
    end
  end
  _relative_exits!(other_exit, totals)
  return rates, exit, other_exit
end

function _trajectory_jump!(work, m, p, i, period, event)
  rates = zeros(length(m.graph.states))
  edge = transition(m.graph, event.transition)
  r = getproperty(m.rates, event.transition)
  j = event.individual
  for (s, state) in enumerate(m.graph.states)
    work.states[i] = state
    work.states[j] === edge.from || continue
    rates[s] = _hazard(r, m, p, j, work.states, period, nothing, nothing)
  end
  return rates
end

function _uniformization(g, rates, exit, extras=0, duration=1.0)
  peak = maximum(exit)
  omega = iszero(peak) ? 0.0 : max(nextfloat(peak), peak + min(peak / 2, floatmax(Float64) - peak))
  isfinite(omega) || throw(ArgumentError("Uniformization rate exceeds floating-point range"))
  # During initialization only, extra grid points help reach a rare endpoint.
  # Give each point probability q / (Ω + extras/Δ), so the expected number
  # of real jumps before conditioning remains qΔ even on a fine partition.
  # Using q/Ω here can multiply the path length at each new individual.
  logomega = log(omega)
  if extras > 0 && omega > 0
    logomega = _report_logadd(logomega, log(extras) - log(duration))
  end
  edges = [Tuple{Int,Float64}[(k, log(rates[k]) - logomega) for k in g.outgoing[s] if rates[k] > 0]
           for s in g.states]
  hold = if iszero(omega)
    zeros(length(exit))
  elseif extras > 0
    [log1p(-exp(log(q) - logomega)) for q in exit]
  else
    log1p.(-exit ./ omega)
  end
  return omega, _PathKernel(edges, hold)
end

const _GRID_CAPACITY = "Conditional path grid exceeds max_grid. Check rates and time units, or increase max_grid."
_grid_capacity_error(err) = err isa ArgumentError && err.msg == _GRID_CAPACITY
function _check_grid(needed, available)
  needed <= available || throw(ArgumentError(_GRID_CAPACITY))
end

function _path_grid!(rng, grid, start, stop, rate, extras, available)
  mass = (stop - start) * rate
  mass <= typemax(Int) ÷ 2 || throw(ArgumentError("Uniformization count exceeds integer range"))
  count = mass > 0 ? rand(rng, Poisson(mass)) + extras : extras
  _check_grid(count, available - length(grid))
  for _ in 1:count
    t = start + (stop - start) * rand(rng)
    start < t < stop && push!(grid, t)
  end
  return grid
end

# For MCMC the only new grid points are virtual jumps drawn from their
# conditional Poisson process. An initializer can supply extra opportunities
# as it only needs to construct a supported path.
function _opportunities!(rng, grid, g, known, j, s, lo, hi, omega, exit, extras, indices, available)
  empty!(grid)
  time = lo
  while j <= length(known) && known[j].time < hi
    e = known[j]
    _path_grid!(rng, grid, time, e.time, omega - exit[s], 0, available - 1)
    push!(grid, e.time)
    s = indices[transition(g, e.transition).to]
    time = e.time
    j += 1
  end
  _path_grid!(rng, grid, time, hi, omega - exit[s], extras, available)
  sort!(unique!(grid))
  return j, s
end

# With local hazards, only potential donors to i and recipients from i
# can change the focal generator or the state-dependent part of survival.
# Use structural support, including pairs inactive in the current path.
function _path_neighbors(work, m, i)
  table = _configure!(work.updates, m)
  table === nothing && return nothing
  neighbors = falses(length(m.initial))
  for (k, r) in enumerate(values(m.rates))
    r isa SourceRates || continue
    recipients = table.reverse[k]
    recipients === nothing && return nothing
    for j in _candidates(r, i, m.initial)
      neighbors[j] = true
    end
    for j in recipients[i]
      neighbors[j] = true
    end
  end
  return neighbors
end

function _path_steps(rng, work, m, h, p, i, indices, requirements, visits;
                     guided=0, affected=nothing, max_grid=100000)
  a, b = m.window
  g = m.graph
  initial = indices[m.initial[i]]
  ns = length(g.states)
  zeroes = zeros(ns)
  identity = _PathKernel([Tuple{Int,Float64}[] for _ in 1:ns], zeroes)
  include_others = guided == 0
  neighbors = include_others ? _path_neighbors(work, m, i) : nothing
  known = include_others ? collect(events_for(h, i)) : Event[]
  pins = Dict{Float64,Int}()
  others = Dict{Float64,Event}()
  bounds = Float64[b; m.changes; collect(keys(visits))]
  for e in h
    e.individual == i && continue
    t = _time_key(e.time)
    others[t] = e
    (neighbors === nothing || neighbors[e.individual]) && push!(bounds, t)
  end
  for requirement in requirements, (lo, hi) in values(requirement.windows)
    a < lo <= b && push!(bounds, lo)
    a < hi <= b && push!(bounds, hi)
    lo == hi && (pins[_time_key(lo)] = first(requirement.marks))
  end
  deleteat!(bounds, findall(==(a), bounds))
  sort!(unique!(map!(_time_key, bounds, bounds)))
  _check_grid(length(bounds), max_grid)
  _reset!(work, m)
  s, j, period, lo = initial, 1, 1, a
  cursor = 1
  grid = Float64[]
  steps = _PathStep[]
  for hi in bounds
    rates, exit, other_exit = _trajectory_rates!(work, m, p, i, period, include_others)
    omega, kernel = _uniformization(g, rates, exit, guided, hi - lo)
    extras = omega > 0 ? guided : 0
    available = max_grid - length(steps) - 1
    j, s = _opportunities!(rng, grid, g, known, j, s, lo, hi, omega, exit, extras, indices, available)
    time = lo
    for t in grid
      # A rounded virtual time can coincide with an omitted boundary.
      haskey(others, _time_key(t)) && continue
      push!(steps, _PathStep(t, t - time, other_exit, kernel, zeroes, false))
      time = t
    end
    changed = _next_change(m, period) == hi
    changed && (period += 1)
    other = get(others, hi, nothing)
    if neighbors !== nothing && other !== nothing
      # A recipient of i can also be exposed to someone outside this
      # neighborhood. Restore those states before evaluating its jump.
      while cursor <= length(h.events) && h.events[cursor].time < hi
        e = h.events[cursor]
        if e.individual != i && !neighbors[e.individual]
          work.states[e.individual] = transition(g, e.transition).to
        end
        cursor += 1
      end
    end
    pin = get(pins, hi, 0)
    pin != 0 && other !== nothing && return nothing
    boundary_kernel = identity
    if pin != 0
      edge = g.transitions[pin]
      event = Event(1, i, edge.name, hi)
      rate = _trajectory_jump!(work, m, p, i, period, event)[indices[edge.from]]
      edges = [Tuple{Int,Float64}[] for _ in 1:ns]
      rate > 0 && push!(edges[indices[edge.from]], (pin, log(rate)))
      boundary_kernel = _PathKernel(edges, fill(-Inf, ns))
    end
    if j <= length(known) && known[j].time == hi
      if pin == 0
        # A free jump initialized at a fixed boundary uses the rates
        # after an exogenous change and precedes the right-state test.
        if changed
          rates, exit, _ = _trajectory_rates!(work, m, p, i, period, false)
          _, boundary_kernel = _uniformization(g, rates, exit)
        else
          boundary_kernel = kernel
        end
      end
      s = indices[transition(g, known[j].transition).to]
      j += 1
    end
    emission = get(visits, hi, zeroes)
    if other !== nothing
      if include_others || (affected !== nothing && other.id in affected)
        emission = emission .+ log.(_trajectory_jump!(work, m, p, i, period, other))
      end
      work.states[other.individual] = transition(g, other.transition).to
    end
    push!(steps, _PathStep(hi, hi - time, other_exit, boundary_kernel, emission, pin != 0))
    lo = hi
  end
  return steps
end

function _increment_path_count(requirement, count, mark, step)
  if count == requirement.last || !(mark in requirement.marks)
    return count
  end
  next = count + 1
  lo, hi = get(requirement.windows, next, (-Inf, Inf))
  lo <= step.time <= hi || return -1
  lo == hi && !step.pinned && return -1
  return next
end

function _path_destinations(f, state::Tuple{Int,NTuple{N,Int}}, step, requirements,
                            destinations, needed) where N
  from, counts = state
  survival = -step.other_exit[from] * step.gap
  hold = survival + step.kernel.hold[from] + step.emission[from]
  if isfinite(hold) && all(counts[j] >= needed[j] for j in 1:N)
    f(state, 0, hold)
  end
  for (mark, weight) in step.kernel.edges[from]
    next = ntuple(j -> _increment_path_count(requirements[j], counts[j], mark, step), N)
    all(next[j] >= needed[j] for j in 1:N) || continue
    to = destinations[mark]
    mass = survival + weight + step.emission[to]
    isfinite(mass) && f((to, next), mark, mass)
  end
  return nothing
end

function _required_by(requirement, time)
  count = 0
  for (n, (_, hi)) in requirement.windows
    hi <= time && (count = max(count, n))
  end
  return count
end

function _path_sample(rng, weights)
  peak = maximum(last, weights)
  total = sum(exp(last(w) - peak) for w in weights)
  u = rand(rng) * total
  for w in weights
    u -= exp(last(w) - peak)
    u < 0 && return first(w)
  end
  return first(last(weights))
end

function _filter_trajectory(rng, g, steps, initial, indices, requirements::NTuple{N,_PathRequirement}) where N
  State = Tuple{Int,NTuple{N,Int}}
  initial_state = (initial, ntuple(_ -> 0, N))
  messages = Dict{State,Float64}[Dict(initial_state => 0.0)]
  destinations = [indices[edge.to] for edge in g.transitions]
  deadlines = [ntuple(j -> _required_by(requirements[j], step.time), N) for step in steps]
  for (step, needed) in zip(steps, deadlines)
    next = Dict{State,Float64}()
    for (state, weight) in last(messages)
      _path_destinations(state, step, requirements, destinations, needed) do dest, mark, mass
        next[dest] = _report_logadd(get(next, dest, -Inf), weight + mass)
      end
    end
    isempty(next) && return nothing
    scale = maximum(values(next))
    for state in keys(next)
      next[state] -= scale
    end
    push!(messages, next)
  end

  state = _path_sample(rng, collect(last(messages)))
  events = Tuple{Float64,Int}[]
  options = Pair{Tuple{State,Int},Float64}[]
  for j in length(steps):-1:1
    step, needed = steps[j], deadlines[j]
    empty!(options)
    for (previous, weight) in messages[j]
      _path_destinations(previous, step, requirements, destinations, needed) do dest, mark, mass
        if dest == state
          push!(options, (previous, mark) => weight + mass)
        end
      end
    end
    state, mark = _path_sample(rng, options)
    mark == 0 || push!(events, (step.time, mark))
  end
  return reverse!(events)
end

function _path_history(h, g, i, events)
  kept = [e for e in h if e.individual != i]
  old = Dict((_time_key(e.time), e.transition) => e.id for e in events_for(h, i))
  used = Set(e.id for e in h)
  nextid = 1
  for (time, mark) in events
    name = g.transitions[mark].name
    id = get(old, (_time_key(time), name), 0)
    if id == 0
      while nextid in used
        nextid += 1
      end
      id = nextid
      nextid += 1
    end
    push!(kept, Event(id, i, name, time))
  end
  return History(g, h.initial, h.window, kept)
end

function _conditional_history(rng, work, problem, h, p, i, indices, requirements, visits;
                              guided=0, affected=nothing, max_grid=100000)
  initial = indices[h.initial[i]]
  at_start = get(visits, _time_key(h.window[1]), nothing)
  at_start !== nothing && !isfinite(at_start[initial]) && return nothing
  steps = _path_steps(rng, work, problem.model, h, p, i, indices, requirements, visits;
                      guided=guided, affected=affected, max_grid=max_grid)
  steps === nothing && return nothing
  g = problem.model.graph
  events = _filter_trajectory(rng, g, steps, initial, indices, Tuple(requirements))
  return events === nothing ? nothing : _path_history(h, g, i, events)
end

function apply_move(rng, move::ConditionalPath, problem, draw, work)
  problem.model.conditioning === :fixed ||
    throw(ArgumentError("ConditionalPath requires fixed follow-up"))
  isempty(problem.hidden) && return _path_accept(rng, work, problem, draw, nothing, 0.0)
  h, p, m = draw.history, draw.parameters, problem.model
  allunique(_time_key(e.time) for e in h) ||
    throw(ArgumentError("ConditionalPath requires distinct event times"))
  i = move.individual == 0 ? rand(rng, problem.hidden) : move.individual
  i in problem.hidden || throw(ArgumentError("ConditionalPath must select a hidden individual"))
  indices = Dict(s => j for (j, s) in enumerate(m.graph.states))
  visits = _path_visits(problem, p, i)
  _sample_emissions(problem, i, visits)
  requirements = _path_requirements(problem, i)
  proposed = _conditional_history(rng, work, problem, h, p, i, indices, requirements, visits;
                                  max_grid=move.max_grid)
  proposed === nothing && return _path_accept(rng, work, problem, draw, nothing, 0.0)
  return _path_accept(rng, work, problem, draw, proposed, 0.0; conditional=true)
end

function _move_kind(::ConditionalPath, problem)
  pure = problem.model.conditioning === :fixed && problem.model.tnprior === nothing &&
         problem.nmax == typemax(Int) && !(problem.model isa EpidemicModel{PhyloILM}) &&
         all(law isa VisitSchedule for (law, _) in _observations(problem.law, problem.data))
  return pure ? :gibbs : :mh
end
