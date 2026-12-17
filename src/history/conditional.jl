"""
    ConditionalPath([individual])

Resample a complete trajectory by auxiliary uniformization. The proposal uses
the person's exposure, test results, pinned and bounded events, and both the
jump rates and waiting times of other people. Select a person uniformly from
the hidden roster, or supply a fixed hidden index. The continuous-time draw
can change the number of jumps. Other evidence, including delayed reports
and sequence data, can require a Metropolis correction.
"""
struct ConditionalPath
  individual::Int
  function ConditionalPath(individual::Integer=0)
    individual >= 0 || throw(ArgumentError("Use a positive individual index or omit it"))
    return new(individual)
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

# Equal signed zeros refer to the same event or visit time.
_path_date(time) = iszero(time) ? 0.0 : time

function _path_visits(problem, p, i)
  states = problem.model.graph.states
  visits = Dict{Float64,Vector{Float64}}()
  for (law, data) in _observations(problem.law, problem.data)
    law isa VisitSchedule || continue
    for (k, (person, time)) in enumerate(law.visits)
      person == i || continue
      emission = get!(() -> zeros(length(states)), visits, _path_date(time))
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
      time = _path_date(sample.time)
      visits[time] = haskey(visits, time) ? visits[time] .+ mask : copy(mask)
    end
  end
  return visits
end

function _path_visit_score(h, visits, i, indices)
  score = 0.0
  for t in sort!(collect(keys(visits)))
    score += visits[t][indices[state_at(h, i, t)]]
  end
  return score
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

function _trajectory_rates!(work, m, p, i, period, include_others)
  rates = zeros(length(m.graph.transitions))
  other_exit = zeros(length(m.graph.states))
  exit = similar(other_exit)
  for (s, state) in enumerate(m.graph.states)
    work.states[i] = state
    _rates!(work, m, p, period, include_others ? 0 : i)
    focal = 0.0
    others = 0.0
    for a in eachindex(work.rates)
      rate = work.rates[a]
      if work.person[a] == i
        rates[work.edge[a]] = rate
        focal += rate
      else
        others += rate
      end
    end
    exit[s] = focal
    other_exit[s] = others
  end
  # State-independent survival is common to every conditional trajectory.
  other_exit .-= minimum(other_exit)
  return rates, exit, other_exit
end

function _trajectory_jump!(work, m, p, i, period, event)
  rates = zeros(length(m.graph.states))
  k = m.graph.index[event.transition]
  for (s, state) in enumerate(m.graph.states)
    work.states[i] = state
    _rates!(work, m, p, period, event.individual)
    rates[s] = _jump_rate(work, event.individual, k)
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

function _path_grid!(rng, grid, start, stop, rate, extras=0)
  mass = (stop - start) * rate
  isfinite(mass) || throw(ArgumentError("Uniformization count exceeds floating-point range"))
  count = mass > 0 ? rand(rng, Poisson(mass)) + extras : extras
  for _ in 1:count
    t = start + (stop - start) * rand(rng)
    start < t < stop && push!(grid, t)
  end
  return grid
end

# For MCMC the only new grid points are virtual jumps drawn from their
# conditional Poisson process. An initializer can supply extra opportunities
# as it only needs to construct a supported path.
function _opportunities!(rng, grid, g, known, j, s, lo, hi, omega, exit, extras, indices)
  empty!(grid)
  time = lo
  while j <= length(known) && known[j].time < hi
    e = known[j]
    _path_grid!(rng, grid, time, e.time, omega - exit[s])
    push!(grid, e.time)
    s = indices[transition(g, e.transition).to]
    time = e.time
    j += 1
  end
  _path_grid!(rng, grid, time, hi, omega - exit[s], extras)
  sort!(unique!(grid))
  return j, s
end

function _path_steps(rng, work, m, h, p, i, indices, requirements, visits;
                     guided=0, affected=nothing)
  a, b = m.window
  g = m.graph
  initial = indices[m.initial[i]]
  ns = length(g.states)
  zeroes = zeros(ns)
  identity = _PathKernel([Tuple{Int,Float64}[] for _ in 1:ns], zeroes)
  include_others = guided == 0
  others = Dict(_path_date(e.time) => e for e in h if e.individual != i)
  known = include_others ? collect(events_for(h, i)) : Event[]
  pins = Dict{Float64,Int}()
  bounds = Float64[b; m.changes; collect(keys(others)); collect(keys(visits))]
  for requirement in requirements, (lo, hi) in values(requirement.windows)
    a < lo <= b && push!(bounds, lo)
    a < hi <= b && push!(bounds, hi)
    lo == hi && (pins[_path_date(lo)] = first(requirement.marks))
  end
  deleteat!(bounds, findall(==(a), bounds))
  sort!(unique!(map!(_path_date, bounds, bounds)))
  _reset!(work, m)
  s, j, period, lo = initial, 1, 1, a
  grid = Float64[]
  steps = _PathStep[]
  for hi in bounds
    rates, exit, other_exit = _trajectory_rates!(work, m, p, i, period, include_others)
    omega, kernel = _uniformization(g, rates, exit, guided, hi - lo)
    extras = omega > 0 ? guided : 0
    j, s = _opportunities!(rng, grid, g, known, j, s, lo, hi, omega, exit, extras, indices)
    time = lo
    for t in grid
      push!(steps, _PathStep(t, t - time, other_exit, kernel, zeroes, false))
      time = t
    end
    changed = _next_change(m, period) == hi
    changed && (period += 1)
    other = get(others, hi, nothing)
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
  old = Dict((_path_date(e.time), e.transition) => e.id for e in events_for(h, i))
  used = Set(e.id for e in h)
  nextid = 1
  for (time, mark) in events
    name = g.transitions[mark].name
    id = get(old, (_path_date(time), name), 0)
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
                              guided=0, affected=nothing)
  initial = indices[h.initial[i]]
  at_start = get(visits, _path_date(h.window[1]), nothing)
  at_start !== nothing && !isfinite(at_start[initial]) && return nothing
  steps = _path_steps(rng, work, problem.model, h, p, i, indices, requirements, visits;
                      guided=guided, affected=affected)
  steps === nothing && return nothing
  g = problem.model.graph
  events = _filter_trajectory(rng, g, steps, initial, indices, Tuple(requirements))
  return events === nothing ? nothing : _path_history(h, g, i, events)
end

function apply_move(rng, move::ConditionalPath, problem, draw, work)
  isempty(problem.hidden) && return _path_accept(rng, work, problem, draw, nothing, 0.0)
  h, p, m = draw.history, draw.parameters, problem.model
  allunique(_path_date(e.time) for e in h) ||
    throw(ArgumentError("ConditionalPath requires distinct event times"))
  i = move.individual == 0 ? rand(rng, problem.hidden) : move.individual
  i in problem.hidden || throw(ArgumentError("ConditionalPath must select a hidden individual"))
  indices = Dict(s => j for (j, s) in enumerate(m.graph.states))
  visits = _path_visits(problem, p, i)
  _sample_emissions(problem, i, visits)
  requirements = _path_requirements(problem, i)
  proposed = _conditional_history(rng, work, problem, h, p, i, indices, requirements, visits)
  proposed === nothing && return _path_accept(rng, work, problem, draw, nothing, 0.0)
  visitdiff = _path_visit_score(h, visits, i, indices) - _path_visit_score(proposed, visits, i, indices)
  if m.conditioning === :fixed
    correction = score -> draw.score.epidemic - score.epidemic + visitdiff
  else
    correction = _path_logdensity!(work, m, h, p; conditioning=:fixed) -
                 _path_logdensity!(work, m, proposed, p; conditioning=:fixed) + visitdiff
  end
  return _path_accept(rng, work, problem, draw, proposed, correction)
end

function _move_kind(::ConditionalPath, problem)
  pure = problem.model.conditioning === :fixed && problem.model.tnprior === nothing &&
         problem.nmax == typemax(Int) && !(problem.model isa EpidemicModel{PhyloILM}) &&
         all(law isa VisitSchedule for (law, _) in _observations(problem.law, problem.data))
  return pure ? :gibbs : :mh
end
