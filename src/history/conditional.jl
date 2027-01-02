"""
    ConditionalPath([individual]; max_grid=100000, source_block=nothing)

Resample a complete trajectory by auxiliary uniformization. The proposal uses
the person's exposure, test results, pinned and bounded events, and both the
jump rates and waiting times of other people. Select a person uniformly from
the hidden roster, or supply a fixed hidden index. The continuous-time draw
can change the number of jumps. Other evidence, including delayed reports
and sequence data, can require a Metropolis correction.

The proposal uses the virtual jumps of
[Rao and Teh (2013)](https://www.jmlr.org/papers/v14/rao13a.html).
It adds possible jump times to the current path, filters forward over
the resulting times and samples states backward. See
[Conditional trajectory updates](@ref) for a worked example.

In a PhyloILM, use `source_block=ResampleSources((i,j))` to sum over
the possible parents of those acquisitions during the correction. Use
`ResampleSources(:all; max_assignments=64)` for all links in a small
outbreak. If the selected episodes are missing or the product exceeds
the limit, propose all parents from their epidemic weights for that
history. Draw integrated parents from their sequence-informed conditional
after the path decision, including on rejection. Sampled shortlists
cannot replace an exact sum here.

The safety limit `max_grid` counts both fixed boundaries and auxiliary
points during one update. Exceeding it stops the calculation with an
error. It does not restrict the target or reject a long path as evidence.
"""
struct ConditionalPath
  individual::Int
  max_grid::Int
  source_block::Union{Nothing,ResampleSources}
  function ConditionalPath(individual::Integer=0; max_grid::Integer=100000, source_block=nothing)
    individual >= 0 || throw(ArgumentError("Use a positive individual index or omit it"))
    max_grid > 0 || throw(ArgumentError("Use a positive max_grid"))
    return new(individual, max_grid, _selected_block(source_block))
  end
end
_move_name(move::ConditionalPath) = _path_name(move)

# A count is capped after the last required occurrence of a set of marks.
# Only combinations reached in the forward pass take up space.
struct _PathRequirement
  marks::BitSet
  windows::Dict{Int,Tuple{Float64,Float64}}
  last::Int
  forbidden::Int
end
_PathRequirement(marks, windows, last) = _PathRequirement(marks, windows, last, typemax(Int))

function _path_requirements(problem, i)
  graph = problem.model.graph
  windows = Dict{Tuple,Dict{Int,Tuple{Float64,Float64}}}()
  forbidden = Dict{Tuple,Int}()
  marks(rule) = Tuple(graph.index[name] for name in _edge_names(graph, rule.transition))
  for k in _window_rows(problem.constraints,i)
    rule = problem.constraints.windows[k]
    rule.individual == i || continue
    dates = get!(Dict{Int,Tuple{Float64,Float64}}, windows, marks(rule))
    dates[rule.occurrence] = (rule.lower, rule.upper)
  end
  for rule in _forbidden(problem.constraints)
    rule.individual == i || continue
    key = marks(rule)
    get!(Dict{Int,Tuple{Float64,Float64}}, windows, key)
    forbidden[key] = min(get(forbidden, key, typemax(Int)), rule.occurrence)
  end
  requirements = _PathRequirement[]
  for key in sort!(collect(keys(windows)))
    dates = windows[key]
    limit = get(forbidden, key, typemax(Int))
    last = haskey(forbidden, key) ? limit-1 : maximum(keys(dates))
    push!(requirements, _PathRequirement(BitSet(key), dates, last, limit))
  end
  return requirements
end

# Use the same per-person index as local observation updates. Joint laws
# that can depend on other paths have no such index.
function _path_visits(problem, p, i; fixed_only=false)
  states = problem.model.graph.states
  visits = Dict{Float64,Vector{Float64}}()
  if problem.observation_index === nothing
    for (law, data) in _observations(problem.law, problem.data)
      law isa VisitSchedule || continue
      rows = (k for k in eachindex(law.visits) if law.visits[k][1] == i)
      _path_emissions!(visits, states, law, data, rows, p, fixed_only)
    end
  else
    for component in problem.observation_index
      component.law isa VisitSchedule || continue
      rows = get(component.rows, i, ())
      _path_emissions!(visits, states, component.law, component.data, rows, p, fixed_only)
    end
  end
  return visits
end

function _path_emissions!(visits, states, law, data, rows, p, fixed_only)
  fixed_only && !_fixed_evidence(law) && return
  for k in rows
    time = law.visits[k][2]
    emission = get!(() -> zeros(length(states)), visits, _time_key(time))
    for (s, state) in enumerate(states)
      emission[s] += _visit_logprob(law, data, k, state, p)
    end
  end
  return nothing
end

function _sample_emissions(problem, i, visits)
  m = problem.model
  genetics = m.genetics
  if genetics !== nothing && genetics.root !== :first_jump_reports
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

# For a state-local model, only exposure from the focal person changes
# the waiting law for the rest of the roster. Use the candidate index
# to visit just those contributions.
function _other_exits(total, reverse, m, p, states, period, i, k, r)
  r isa SourceRates || return total
  states[i] in m.graph.infectious || return total
  from = m.graph.transitions[k].from
  for j in _recipients(reverse[k], states, i)
    j != i && states[j] === from || continue
    total = _add_pair_exit(total, r.pair, p, m.population, j, i, states, period, 1.0)
  end
  return total
end

function _other_exits(total, ::Nothing, m, p, states, period, i, k, r)
  from = m.graph.transitions[k].from
  for j in eachindex(states)
    j != i && states[j] === from || continue
    total = _add_exit(total, m, p, states, period, r, j, 1.0)
  end
  return total
end

function _trajectory_exits!(states, m, p, i, period, reverse, initial)
  totals = fill(initial, length(m.graph.states))
  rates = values(m.rates)
  for (s, state) in enumerate(m.graph.states)
    states[i] = state
    map(rates, ntuple(identity, Val(length(rates)))) do r, k
      totals[s] = _other_exits(totals[s], reverse, m, p, states, period, i, k, r)
    end
  end
  return totals
end

function _relative_exits(totals::AbstractVector{_RateSum})
  smallest = first(totals)
  for total in totals
    _log_difference(total, smallest) < 0 && (smallest = total)
  end
  return [_checked_rate(_log_difference(total, smallest)) for total in totals]
end

_relative_exits(totals::AbstractVector{_ExactRate}) = totals .- minimum(totals)

function _focal_rates!(states, m, p, i, period)
  graph = m.graph
  rates = zeros(length(graph.transitions))
  exit = zeros(length(graph.states))
  # Model rates follow transition order. Visit each concrete callback
  # once and charge its exit rate to the corresponding starting state.
  rules = values(m.rates)
  map(rules, ntuple(identity, Val(length(rules)))) do r, k
    from = graph.transitions[k].from
    states[i] = from
    rates[k] = _hazard(r, m, p, i, states, period, nothing, nothing)
    exit[graph.state_index[from]] += rates[k]
  end
  foreach(_checked_rate, exit)
  return rates, exit
end

function _trajectory_rates!(work, m, p, i, period, include_others; duration=1.0)
  states = work.states
  rates, exit = _focal_rates!(states, m, p, i, period)
  include_others || return rates, exit, zeros(length(exit))
  table = _configure!(work.updates, m)
  reverse = table === nothing ? nothing : table.reverse
  totals = _trajectory_exits!(states, m, p, i, period, reverse, _RateSum())
  # The rounding error of the compensation can itself conceal a change.
  # Widen from the original rates before removing the common survival cost.
  wide = any(totals) do total
    cost = _value(total) * duration
    !isfinite(cost) || _wide_replay(cost)
  end
  if wide
    exact = _trajectory_exits!(states, m, p, i, period, reverse, zero(_ExactRate))
    return rates, exit, Float64.(_relative_exits(exact))
  end
  return rates, exit, _relative_exits(totals)
end

function _trajectory_jump!(work, m, p, i, period, event)
  rates = zeros(length(m.graph.states))
  edge = transition(m.graph, event.transition)
  r = values(m.rates)[m.graph.index[event.transition]]
  j = event.individual
  for (s, state) in enumerate(m.graph.states)
    work.states[i] = state
    work.states[j] === edge.from || continue
    rates[s] = _hazard(r, m, p, j, work.states, period, nothing, nothing)
  end
  return rates
end

function _uniformization_rate(exit)
  peak = maximum(exit)
  omega = iszero(peak) ? 0.0 : max(nextfloat(peak), peak + min(peak / 2, floatmax(Float64) - peak))
  isfinite(omega) || throw(ArgumentError("Uniformization rate exceeds floating-point range"))
  return omega
end

function _uniformization_kernel(g, rates, exit, extras, duration, omega)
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
  return _PathKernel(edges, hold)
end

function _uniformization(g, rates, exit, extras=0, duration=1.0)
  omega = _uniformization_rate(exit)
  return omega, _uniformization_kernel(g, rates, exit, extras, duration, omega)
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
  unique!(sort!(grid))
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

# Conditional grids and boundaries are in increasing time order. Preserve
# the last other event at a tie. Return its index (zero if absent)
# so a lookup need not allocate a copy of the event.
@inline function _other_event_index(h, i, row, time)
  events = h.events
  while row <= length(events) && events[row].time < time
    row += 1
  end
  other = 0
  # Keep row at the start of a matching group for a repeated lookup.
  k = row
  while k <= length(events) && events[k].time == time
    events[k].individual != i && (other = k)
    k += 1
  end
  return row, other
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
  # Irrelevant jumps need no grid points during initialization either.
  # A repair can condition on a particular bystander jump. Keep the
  # complete grid in that case to evaluate the required jump density.
  neighbors = affected === nothing ? _path_neighbors(work, m, i) : nothing
  known = include_others ? collect(events_for(h, i)) : Event[]
  pins = Dict{Float64,BitSet}()
  row = 1
  bounds = Float64[b; m.changes; collect(keys(visits))]
  for e in h
    e.individual == i && continue
    t = _time_key(e.time)
    (neighbors === nothing || neighbors[e.individual]) && push!(bounds, t)
  end
  for requirement in requirements, (lo, hi) in values(requirement.windows)
    a < lo <= b && push!(bounds, lo)
    a < hi <= b && push!(bounds, hi)
    lo == hi && (pins[_time_key(lo)] = requirement.marks)
  end
  filter!(!=(a),bounds)
  unique!(sort!(map!(_time_key,bounds,bounds)))
  _check_grid(length(bounds), max_grid)
  _reset!(work, m)
  s, j, period, lo = initial, 1, 1, a
  cursor = 1
  grid = Float64[]
  steps = sizehint!(_PathStep[], length(bounds))
  for hi in bounds
    duration = hi - lo
    rates, exit, other_exit = _trajectory_rates!(work, m, p, i, period, include_others; duration=duration)
    all(isfinite, other_exit) || throw(DomainError(other_exit, "The change in bystander exit rates must be finite"))
    omega = _uniformization_rate(exit)
    extras = omega > 0 ? guided : 0
    available = max_grid - length(steps) - 1
    j, s = _opportunities!(rng, grid, g, known, j, s, lo, hi, omega, exit, extras, indices, available)
    # Most intervals end at another person's event with no opportunity
    # for a focal jump. Only form a kernel where it can be used.
    at_boundary = j <= length(known) && known[j].time == hi
    kernel = isempty(grid) && !at_boundary ? identity :
             _uniformization_kernel(g, rates, exit, guided, duration, omega)
    time = lo
    for t in grid
      # A rounded virtual time can coincide with an omitted boundary.
      row, overlap = _other_event_index(h, i, row, t)
      iszero(overlap) || continue
      push!(steps, _PathStep(t, t - time, other_exit, kernel, zeroes, false))
      time = t
    end
    changed = _next_change(m, period) == hi
    changed && (period += 1)
    row, index = _other_event_index(h, i, row, hi)
    if neighbors !== nothing && !iszero(index)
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
    pin = get(pins, hi, nothing)
    pin !== nothing && !iszero(index) && return nothing
    boundary_kernel = identity
    if pin !== nothing
      edges = [Tuple{Int,Float64}[] for _ in 1:ns]
      for mark in pin
        edge = g.transitions[mark]
        event = Event(1, i, edge.name, hi)
        rate = _trajectory_jump!(work, m, p, i, period, event)[indices[edge.from]]
        rate > 0 && push!(edges[indices[edge.from]], (mark, log(rate)))
      end
      boundary_kernel = _PathKernel(edges, fill(-Inf, ns))
    end
    if at_boundary
      if pin === nothing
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
    if !iszero(index)
      other = h.events[index]
      if include_others || (affected !== nothing && other.id in affected)
        emission = emission .+ log.(_trajectory_jump!(work, m, p, i, period, other))
      end
      work.states[other.individual] = transition(g, other.transition).to
    end
    push!(steps, _PathStep(hi, hi - time, other_exit, boundary_kernel, emission, pin !== nothing))
    lo = hi
  end
  return steps
end

function _increment_path_count(requirement, count, mark, step)
  mark in requirement.marks || return count
  count + 1 == requirement.forbidden && return -1
  count == requirement.last && return count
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
  # A hash table is needed only while merging routes to a destination.
  # Keep each completed step as a contiguous range for backward sampling.
  messages = Pair{State,Float64}[initial_state => 0.]
  offsets = sizehint!([1,2],length(steps)+2)
  weights(j) = view(messages,offsets[j]:offsets[j+1]-1)
  next = Dict{State,Float64}()
  destinations = [indices[edge.to] for edge in g.transitions]
  deadlines = [ntuple(j -> _required_by(requirements[j], step.time), N) for step in steps]
  for (j,step) in enumerate(steps)
    needed = deadlines[j]
    empty!(next)
    for (state, weight) in weights(j)
      _path_destinations(state, step, requirements, destinations, needed) do dest, mark, mass
        next[dest] = _report_logadd(get(next, dest, -Inf), weight + mass)
      end
    end
    isempty(next) && return nothing
    scale = maximum(values(next))
    for (state,weight) in next
      push!(messages,state => (weight-scale))
    end
    push!(offsets,length(messages)+1)
  end

  state = _path_sample(rng, weights(length(steps)+1))
  events = Tuple{Float64,Int}[]
  options = Pair{Tuple{State,Int},Float64}[]
  for j in length(steps):-1:1
    step, needed = steps[j], deadlines[j]
    if all(isempty,step.kernel.edges)
      # Only a hold could have reached this state. Preserve the one
      # random draw consumed per grid point by backward sampling.
      rand(rng)
      continue
    end
    empty!(options)
    for (previous, weight) in weights(j)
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
  # A sampled path can leave every jump in place, particularly after
  # repeated negative tests. Reuse its history and marginal score. The
  # caller must still complete the move, including any source update.
  previous = events_for(h, i)
  same(step, event) = step[1] == event.time && g.transitions[step[2]].name === event.transition
  length(events) == length(previous) &&
    all(same(step, event) for (step, event) in zip(events, previous)) && return h

  path = Event[]
  old = Dict((_time_key(e.time), e.transition) => e.id for e in previous)
  used = nothing
  nextid = 1
  for (time, mark) in events
    name = g.transitions[mark].name
    id = get(old, (_time_key(time), name), 0)
    if id == 0
      used === nothing && (used = _reserved_ids(h,length(h) + length(events)))
      id = _free_id(used,nextid)
      nextid = id + 1
    end
    push!(path, Event(id, i, name, time))
  end
  return _replace_path(h, ReplacePath(i, path))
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

apply_move(rng, move::ConditionalPath, problem, draw, work) =
  _selected_path(rng, move, problem, draw, work, move.individual)

function _selected_path(rng, move::ConditionalPath, problem, draw, work, person)
  problem.model.conditioning === :fixed ||
    throw(ArgumentError("ConditionalPath requires fixed follow-up"))
  block = _path_source_block(problem.model, move.source_block)
  isempty(problem.hidden) && return _path_accept(rng, work, problem, draw, nothing, 0.; source_block=block)
  h, p, m = draw.history, draw.parameters, problem.model
  all(k -> h.events[k-1].time < h.events[k].time, 2:length(h)) ||
    throw(ArgumentError("ConditionalPath requires distinct event times"))
  i = person == 0 ? rand(rng, problem.hidden) : person
  i in problem.hidden || throw(ArgumentError("ConditionalPath must select a hidden individual"))
  indices = m.graph.state_index
  visits = _path_visits(problem, p, i)
  _sample_emissions(problem, i, visits)
  requirements = _path_requirements(problem, i)
  proposed = _conditional_history(rng, work, problem, h, p, i, indices, requirements, visits;
                                  max_grid=move.max_grid)
  return _path_accept(rng, work, problem, draw, proposed, 0.0; conditional=true, source_block=block)
end

function _move_kind(::ConditionalPath, problem)
  pure = problem.model.conditioning === :fixed && problem.model.tnprior === nothing &&
         isempty(_durations(problem.constraints)) &&
         problem.nmax == typemax(Int) && !(problem.model isa EpidemicModel{PhyloILM}) &&
         all(law isa VisitSchedule for (law, _) in _observations(problem.law, problem.data))
  return pure ? :gibbs : :mh
end
