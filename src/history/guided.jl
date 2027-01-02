"""
    GuidedStart(; proposals=4, backtracks=64, refinement=1, disperse=true, max_grid=100000)

Construct supported starting paths from hard event constraints, visits,
reports and dated samples. Local paths can include hidden exposures. When
a required jump has no incoming risk, try revising earlier paths in the
hidden roster. The result is verified against the fitted model.

`proposals` controls local candidates for reporting evidence and
`backtracks` limits upstream revisions per attempt. Each refinement pass
updates the hidden roster before saving the starting draw. Set
`disperse=false` to use the model's starting parameter values, or supply
parameter overrides to `start!`. The per-person grid safety limit
`max_grid` also applies to refinement. See [`ConditionalPath`](@ref).
"""
struct GuidedStart
  proposals::Int
  backtracks::Int
  refinement::Int
  disperse::Bool
  max_grid::Int

  function GuidedStart(; proposals::Integer=4, backtracks::Integer=64,
                       refinement::Integer=1, disperse::Bool=true, max_grid::Integer=100000)
    proposals > 0 && backtracks >= 0 && refinement >= 0 ||
      throw(ArgumentError("Use positive proposals and nonnegative backtracks and refinement"))
    max_grid > 0 || throw(ArgumentError("Use a positive max_grid"))
    return new(proposals, backtracks, refinement, disperse, max_grid)
  end
end

"""
    StartExhausted

A bounded search ended before every chain had a supported state.
`attempts` counts attempts per chain, `failures` describes the last failed
checks and `elapsed` is in seconds. Exhaustion alone cannot establish
that the observations are inconsistent.
"""
struct StartExhausted <: Exception
  reason::String
  attempts::Vector{Int}
  failures::Vector{String}
  elapsed::Float64
end
StartExhausted(reason::String) = StartExhausted(reason, Int[], String[], 0.0)

Base.showerror(io::IO, e::StartExhausted) = print(io, e.reason)

struct _GuidedEvidence
  requirements::Vector{_PathRequirement}
  visits::Dict{Float64,Vector{Float64}}
  reports::Vector{Tuple{DelayedReports,Vector{Report}}}
  deadline::Float64
end

function _guided_reports(problem, i, requirements)
  m = problem.model
  a, b = m.window
  reports = Tuple{DelayedReports,Vector{Report}}[]
  for (law, data) in _observations(problem.law, problem.data)
    law isa DelayedReports || continue
    personal = sort!(Report[r for r in data if r.individual == i]; by=r -> r.time)
    coverage = get(law.coverage, i, Tuple{Float64,Float64}[])
    isempty(coverage) && isempty(personal) && continue
    for r in personal
      any(lo <= r.time <= hi for (lo, hi) in coverage) ||
        throw(ArgumentError("Report for individual $i at $(r.time) is outside reporting coverage"))
    end
    isempty(personal) || law.detection != 0 ||
      throw(ArgumentError("Reports have zero detection probability for individual $i"))
    local_law = DelayedReports(law.transitions, Dict(i => coverage); delay=law.delay,
                               detection=law.detection, suppress_on=law.suppress_on,
                               force=law.force, recurrent=law.recurrent)
    if !isempty(personal) || (law.detection isa Real && law.delay isa UnivariateDistribution)
      push!(reports, (local_law, personal))
    end
    isempty(personal) && continue

    # With anonymous recurrent reports, the kth report requires at least k
    # eligible onsets by its date. It need not come from the kth onset.
    explicit = !law.recurrent || all(r.occurrence > 0 for r in personal)
    shortest = law.delay isa ContinuousUnivariateDistribution ? minimum(law.delay) : 0.0
    longest = law.delay isa ContinuousUnivariateDistribution ? maximum(law.delay) : Inf
    windows = Dict{Int,Tuple{Float64,Float64}}()
    for (k, r) in enumerate(personal)
      occurrence = law.recurrent ? (explicit ? r.occurrence : k) : 1
      lo = explicit ? max(a, r.time - longest) : a
      hi = min(b, r.time - shortest)
      lo < hi || throw(ArgumentError("No onset time for the report of individual $i at $(r.time)"))
      windows[occurrence] = (lo, hi)
    end
    marks = BitSet(m.graph.index[t] for t in _report_marks(m.graph, law.transitions))
    push!(requirements, _PathRequirement(marks, windows, maximum(keys(windows))))
  end
  return reports
end

function _guided_evidence(problem, p, i)
  requirements = _path_requirements(problem, i)
  visits = _sample_emissions(problem, i, _path_visits(problem, p, i))
  reports = _guided_reports(problem, i, requirements)
  deadline = Inf
  for requirement in requirements, (_, hi) in values(requirement.windows)
    deadline = min(deadline, hi)
  end
  # Only a visit that rules out staying in the initial state can
  # require an upstream exposure. Keep all visits as path constraints.
  m = problem.model
  initial = findfirst(==(m.initial[i]), m.graph.states)
  for (time, emission) in visits
    emission[initial] == -Inf && (deadline = min(deadline, time))
  end
  return _GuidedEvidence(requirements, visits, reports, deadline)
end

function _reachable_states(g, initial)
  reached = Set([initial])
  states = [initial]
  while !isempty(states)
    state = pop!(states)
    for k in g.outgoing[state]
      next = g.transitions[k].to
      next in reached && continue
      push!(reached, next)
      push!(states, next)
    end
  end
  return reached
end

function _guided_conflicts(problem, i, evidence, visits, reachable, indices)
  m = problem.model
  g = m.graph
  pins = Dict{Float64,Transition}()
  for requirement in evidence.requirements
    earliest = -Inf
    for ordinal in sort!(collect(keys(requirement.windows)))
      lo, hi = requirement.windows[ordinal]
      earliest < hi ||
        throw(ArgumentError("Occurrence windows conflict for individual $i at time $hi"))
      earliest = max(earliest, lo)
      if lo == hi
        pins[_time_key(lo)] = g.transitions[first(requirement.marks)]
      end
    end
    isempty(requirement.windows) || any(g.transitions[k].from in reachable[m.initial[i]] for k in requirement.marks) ||
      throw(ArgumentError("A required transition is unreachable for individual $i"))
  end

  start = m.window[1]
  possible = Set([m.initial[i]])
  for time in sort!(union(collect(keys(visits)), collect(keys(pins))))
    if time > start
      possible = union((reachable[s] for s in possible)...)
    end
    if haskey(pins, time)
      pin = pins[time]
      pin.from in possible ||
        throw(ArgumentError("Pinned transition $(pin.name) at $time is unreachable for individual $i"))
      possible = Set([pin.to])
    end
    if haskey(visits, time)
      emission = visits[time]
      filter!(s -> isfinite(emission[indices[s]]), possible)
      isempty(possible) &&
        throw(ArgumentError("Observation at $time is unreachable for individual $i"))
    end
  end
  return nothing
end

# A reporting callback can depend on someone whose path has yet to be
# drawn. Use only necessary timing and suppression constraints in that
# case. Score the callback on the complete roster before accepting a start.
function _guide_report_score(path, law, data, p, i)
  if law.detection isa Real && law.delay isa UnivariateDistribution
    return observation_loglikelihood(path, law, data, p)
  end
  isempty(data) && return 0.0
  onsets = _report_onsets(path, law, i)
  for r in data
    matched = any(onsets) do row
      onset, stop, k = row
      (r.occurrence == 0 || k == r.occurrence) &&
        _report_time_supported(r.time, onset.time, stop, law.coverage[i])
    end
    matched || return -Inf
  end
  return 0.0
end

function _guide_local(rng, work, problem, h, p, i, evidence, indices, initializer, exposure;
                      affected=nothing)
  m = problem.model
  visits = evidence.visits
  if isfinite(exposure)
    visits = copy(visits)
    mask = [s in m.graph.infectious ? 0.0 : -Inf for s in m.graph.states]
    visits[exposure] = haskey(visits, exposure) ? visits[exposure] .+ mask : mask
  end
  if isempty(evidence.requirements) && isempty(visits) && isempty(evidence.reports) &&
      affected === nothing
    return _propagate(rng, work, m, p, problem.nmax, i, h; fitting=true)
  end

  extras = max(2, min(16, length(m.graph.states)))
  attempts = isempty(evidence.reports) ? 1 : initializer.proposals
  candidates = Pair{History,Float64}[]
  for _ in 1:attempts
    path = _conditional_history(rng, work, problem, h, p, i, indices, evidence.requirements,
                                visits; guided=extras, affected=affected, max_grid=initializer.max_grid)
    path === nothing && continue
    _satisfies(path, problem.constraints, i) || continue
    problem.nmax >= count(_ -> true, events_for(path, i)) || continue
    isempty(evidence.reports) && return path
    score = 0.0
    for (law, data) in evidence.reports
      score += _guide_report_score(path, law, data, p, i)
    end
    isfinite(score) && push!(candidates, path => score)
  end
  return isempty(candidates) ? nothing : _path_sample(rng, candidates)
end

function _guide_donors(problem, i, excluded)
  m = problem.model
  acquisitions = [r for (edge, r) in zip(m.graph.transitions, values(m.rates)) if edge.acquisition]
  function possible(j)
    (j == i || j in excluded) && return false
    return any(acquisitions) do r
      !(r isa SourceRates) && return true
      r.candidates !== nothing && !(j in r.candidates[i]) && return false
      return !(r.pair isa AbstractMatrix) || r.pair[j, i] > 0
    end
  end
  return filter(possible, problem.hidden)
end

function _guide_times(rng, start, deadline)
  deadline <= start && return Float64[]
  duration = deadline - start
  return [deadline, start + (0.15 + 0.7 * rand(rng)) * duration]
end

# Try donors who already have incoming risk before asking for earlier paths
# recursively. The same individual cannot be encountered twice on the stack.
function _guide_subject(rng, work, problem, h, p, i, evidence, indices, initializer, budget;
                        exposure=Inf, excluded=Int[], affected=nothing)
  local_path(individual, time, path, affected) =
    _guide_local(rng, work, problem, path, p, individual, evidence[individual], indices,
                 initializer, time; affected=affected)
  path = local_path(i, exposure, h, affected)
  path === nothing || return path
  deadline = min(exposure, evidence[i].deadline)
  isfinite(deadline) || return nothing
  isempty(problem.model.graph.infectious) && return nothing
  excluded = [excluded; i]
  donors = shuffle!(rng, _guide_donors(problem, i, excluded))
  times = _guide_times(rng, h.window[1], deadline)
  deferred = Tuple{Int,Float64}[]
  for time in times, donor in donors
    budget[] > 0 || return nothing
    budget[] -= 1
    upstream = local_path(donor, time, h, nothing)
    if upstream === nothing
      push!(deferred, (donor, time))
      continue
    end
    path = local_path(i, exposure, upstream, affected)
    path === nothing || return path
  end
  for (donor, time) in deferred
    budget[] > 0 || return nothing
    budget[] -= 1
    upstream = _guide_subject(rng, work, problem, h, p, donor, evidence, indices, initializer,
                              budget; exposure=time, excluded=excluded)
    upstream === nothing && continue
    path = local_path(i, exposure, upstream, affected)
    path === nothing || return path
  end
  return nothing
end

function _unsupported_guide_jump(work, m, h, p)
  _reset!(work, m)
  active = zeros(Int, individuals(h))
  for e in h
    i = e.individual
    k = m.graph.index[e.transition]
    edge = m.graph.transitions[k]
    period = _period(m, e.time)
    _rates!(work, m, p, period, i)
    _jump_rate(work, i, k) > 0 || return e
    if edge.acquisition && m.tnprior !== nothing
      r = getproperty(m.rates, e.transition)
      isempty(_source_logs(m, r, p, work.states, active, i, period)) && return e
      active[i] = e.id
    end
    work.states[i] = edge.to
  end
  return nothing
end

function _repair_guide_jump(rng, work, problem, h, p, event, evidence, indices, initializer, budget)
  i = event.individual
  donors = shuffle!(rng, _guide_donors(problem, i, Int[]))
  for donor in donors
    budget[] > 0 || return nothing
    budget[] -= 1
    path = _guide_subject(rng, work, problem, h, p, donor, evidence, indices, initializer,
                          budget; exposure=event.time, excluded=[i], affected=Set([event.id]))
    path === nothing && continue
    unsupported = _unsupported_guide_jump(work, problem.model, path, p)
    (unsupported === nothing || unsupported.time > event.time) && return path
  end
  return nothing
end

function _guided_start(rng, problem, p, fixed, initializer::GuidedStart, disperse::Bool)
  m = problem.model
  work = LikelihoodWorkspace(m)
  indices = Dict(s => j for (j, s) in enumerate(m.graph.states))
  evidence = Dict(i => _guided_evidence(problem, p, i) for i in problem.hidden)
  reachable = Dict(s => _reachable_states(m.graph, s) for s in m.graph.states)
  for i in problem.hidden
    # A visit impossible at one prior draw can be possible at another.
    # Use the actual emissions for sampling and only parameter-independent
    # ones to conclude that a start is structurally impossible.
    visits = disperse ? _sample_emissions(problem, i, _path_visits(problem, p, i; fixed_only=true)) :
                        evidence[i].visits
    _guided_conflicts(problem, i, evidence[i], visits, reachable, indices)
  end
  hidden = Set(problem.hidden)
  held = fixed === nothing ? Event[] : [e for e in fixed if !(e.individual in hidden)]
  path = History(m.graph, m.initial, m.window, held)
  budget = Ref(initializer.backtracks)
  people = shuffle(rng, problem.hidden)
  # For arbitrary callbacks even a noninfectious state can be a
  # prerequisite. Try different construction orders across attempts.
  if _has_local_rates(m)
    sort!(people; by=i -> evidence[i].deadline, alg=MergeSort)
  end
  for i in people
    # An earlier support repair can already have constructed this path
    # under the same local evidence. Preserve its incoming exposures.
    isempty(events_for(path, i)) || continue
    path = _guide_subject(rng, work, problem, path, p, i, evidence, indices, initializer, budget)
    if path === nothing
      deadline = evidence[i].deadline
      detail = isfinite(deadline) ? "with evidence at or before $deadline" : "over follow-up"
      throw(StartExhausted("No supported path for individual $i $detail"))
    end
  end
  e = _unsupported_guide_jump(work, m, path, p)
  while e !== nothing
    path = _repair_guide_jump(rng, work, problem, path, p, e, evidence, indices, initializer, budget)
    path === nothing && throw(StartExhausted(
      "No supported hazard or source for individual $(e.individual)'s $(e.transition) at $(e.time)"))
    e = _unsupported_guide_jump(work, m, path, p)
  end
  return path
end
