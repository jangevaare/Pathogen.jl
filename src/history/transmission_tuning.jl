# Pool only within-chain deviations. Between-chain differences in clock
# and dates may reflect different ancestries, or simply dispersed starts.
mutable struct _ClockMoments
  n::Int
  mean_date::Float64
  mean_rate::Float64
  dates::Float64
  rates::Float64
  cross::Float64
end
_ClockMoments() = _ClockMoments(0, 0., 0., 0., 0., 0.)

function _clock_observation!(m, date, lograte)
  dx, dy = date - m.mean_date, lograte - m.mean_rate
  m.n += 1
  m.mean_date += dx/m.n
  m.mean_rate += dy/m.n
  m.dates += dx*(date - m.mean_date)
  m.rates += dy*(lograte - m.mean_rate)
  m.cross += dx*(lograte - m.mean_rate)
end

function _positive_clock(prior)
  # A signed parameter called clock may be a log rate. Require evidence
  # of the scale before choosing a multiplicative proposal automatically.
  try
    return minimum(prior) >= 0
  catch err
    err isa MethodError || rethrow()
    return false
  end
end

function _clock_pilot(problem, clock, people)
  clock === nothing && return nothing
  clock isa Symbol || throw(ArgumentError("Give the clock parameter name or nothing"))
  if clock === :auto
    problem.model isa EpidemicModel{PhyloILM} || return nothing
    priors = problem.priors
    if priors isa NamedTuple
      haskey(priors,:clock) && !(problem.model.genetics.substitution isa NASM) &&
        _positive_clock(priors.clock) && 0 < problem.parameters.clock < Inf || return nothing
    else
      _absolute_clock(problem.parameters.substitution, priors) &&
        problem.parameters.substitution.λ > 0 || return nothing
    end
    clock = :clock
  end
  # Reuse the validation and episode selection of the eventual proposal.
  pilot = ClockShift(clock; slope=1., people=people)
  _move_kind(pilot, problem)
  return pilot
end

function _record_clock!(moments, move, problem, draw)
  h = draw.history
  selected = _clock_events(problem, h, _clock_people(move, problem))
  isempty(selected) && return
  rate = _clock_value(move, problem, draw.parameters)
  rate > 0 || return
  dates = [e.time for e in acquisitions(h) if haskey(selected,e.id)]
  _clock_observation!(moments, mean(dates), log(rate))
end

function _learn_clock(moments, move, threshold)
  df = sum(m -> max(0,m.n-1), moments)
  x, y = sum(m -> m.dates, moments), sum(m -> m.rates, moments)
  xy = sum(m -> m.cross, moments)
  valid = df > 1 && 0 < x < Inf && 0 < y < Inf && isfinite(xy)
  rho = valid ? clamp(xy/sqrt(x)/sqrt(y), -1., 1.) : missing
  slope = valid ? xy/x : missing
  # Bound a trial shift to two pilot standard deviations in time and
  # one log unit in clock rate. This does not constrain other proposals.
  width = valid ? min(2sqrt(x/df), 1/abs(slope)) : missing
  use = valid && abs(rho) >= threshold && 0 < abs(slope) < Inf && 0 < width < Inf
  step = use ? ClockShift(move.clock; slope=slope, width=width, people=move.people) : nothing
  return (name=move.clock, observations=sum(m -> m.n, moments), correlation=rho,
          slope=slope, width=width, move=step)
end

function _direction_moves(rows, hidden, threshold, max_pairs, notes=nothing)
  max_pairs == 0 && return ()
  pairs = Tuple{Int,Int}[]
  for row in eachrow(rows)
    row.contrast >= threshold || break
    pair = (row.person1,row.person2)
    all(i -> i in hidden, pair) && push!(pairs, pair)
  end
  unique!(pairs)
  if notes !== nothing && length(pairs) > max_pairs
    push!(notes,"Found $(length(pairs)) disputed directions. Added $max_pairs reversals. " *
                "Consider increasing max_pairs if order still differs between chains.")
  end
  # Choose people once. At runtime, let the regular reversible proposal
  # select episodes. It can fail when one of the episodes is absent.
  return Tuple(ReverseTransmission(pair=p) for p in Iterators.take(pairs,min(max_pairs,length(pairs))))
end

function _targeted_links(tables, threshold, max_pairs, max_sources, groups=(), steps=(),
                         proposals=0)
  # A shared-parent change cannot split a pair. Skip the extra single
  # draws only if a broad redraw already covers both recipients.
  paired = Set{_EpisodeKey}()
  if any(m -> m isa ResampleSources && m.children === nothing, steps)
    for move in groups
      children = move isa ChangeSharedSource ? zip(move.pair,move.episodes) : move.children
      union!(paired,children)
    end
  end
  extra = Union{JointIntroductions,ResampleSources}[]
  for row in eachrow(tables.pairs)
    length(extra) < max_pairs && row.contrast >= threshold || break
    push!(extra, JointIntroductions(pair=(row.person1,row.person2),
                                    episodes=(row.episode1,row.episode2)))
  end
  ranks = Tuple{Float64,Int,Int}[]
  for row in eachrow(tables.conflicts)
    (row.person,row.episode) in paired && continue
    if !ismissing(row.source_gap) && row.source_gap >= threshold && row.source_gap > 0
      push!(ranks, (-row.source_gap,row.person,row.episode))
    end
  end
  sort!(ranks)
  for (_, i, k) in ranks[1:min(max_sources,length(ranks))]
    push!(extra, ResampleSources(i; episode=k, proposals=proposals))
  end
  return Tuple(extra)
end

# A disagreement about two common parents can come entirely from
# different dates. Check that both alternatives are eligible for both
# children together in at least one final pilot history. Do this before
# evaluating any sequence likelihood for the proposed group.
function _shared_assignment_count(fit, draw, move, row, traces=nothing, min_present=1, threshold=0.)
  h = draw.history
  model = _draw_model(fit,h,draw.parameters)
  choices = _source_choices(move,model,draw)
  choices === nothing && return 0
  length(choices.options) == 2 || return 0
  function eligible(key)
    i,k = key
    id = 0
    if k > 0
      e = _acquired_event(h,i,k)
      e === nothing && return false
      id = e.id
    end
    parent = EpisodeID(i,id)
    return all(logs -> any(option -> first(option) == parent,logs),choices.options)
  end
  if !eligible((row.source1,row.source_episode1)) || !eligible((row.source2,row.source_episode2))
    traces === nothing && return 0
    # A third possible source can still explain a difference. Recheck
    # the contrasts restricted to the jointly eligible local sources.
    a, b = (row.person1,row.episode1), (row.person2,row.episode2)
    counts = [_pair_counts(t,a,b,true) for t in traces]
    alt = _shared_conflict(counts,a,b,min_present,eligible)
    alt !== nothing && last(alt) >= threshold || return 0
  end
  return choices.rows
end

function _shared_moves(fit, pilots, rows, threshold, max_pairs, max_assignments, notes,
                       traces, min_present)
  max_assignments == 0 && return ()
  steps = Union{ResampleSources,ChangeSharedSource}[]
  skipped = 0
  for row in eachrow(rows)
    length(steps) < max_pairs && row.contrast >= threshold || break
    people = (row.person1,row.person2)
    episodes = (row.episode1,row.episode2)
    # Counting does not allocate the Cartesian product or score any trees.
    check = ResampleSources(people; episodes=episodes, max_assignments=typemax(Int))
    feasible = 0
    for mc in pilots
      n = _shared_assignment_count(fit,mc.current,check,row,traces,min_present,threshold)
      n == 0 && continue
      feasible = n
      n <= max_assignments && break
    end
    if feasible == 0
      skipped += 1
    elseif feasible <= max_assignments
      push!(steps,ResampleSources(people; episodes=episodes, max_assignments=max_assignments))
    else
      push!(steps,ChangeSharedSource(people; episodes=episodes))
      push!(notes,"The parent table for $people exceeded the limit. Try one shared source at a time.")
    end
  end
  if skipped > 0
    push!(notes,"Skipped $skipped joint redraws. No final pilot history allowed two competing parents meeting the contrast threshold.")
  end
  return Tuple(steps)
end

# A one-pass analysis may allow tied latent dates or an unbounded
# report lag. Keep its original transitions and still measure disagreement.
function _pilot_problem(fit::MCMC, pilots)
  bounds = fit.event_extents
  all(b -> b === nothing || 0 <= b[1] <= b[2] < Inf,
      (bounds.infection,bounds.exposure,bounds.removal)) || return nothing
  all(mc -> allunique([e.time for e in mc.current.history]), pilots) || return nothing
  return _course_problem(fit, first(pilots))
end
_pilot_problem(p::InferenceProblem, pilots) = p

function _transmission_plan(plan, steps, extras, notes)
  options = plan.options
  if plan.problem isa InferenceProblem
    steps = (steps..., extras...)
  elseif !isempty(extras)
    previous = haskey(options,:extra_moves) ? options.extra_moves : ()
    options = merge(options, (extra_moves=(previous...,extras...),))
  end
  return SamplingPlan(plan.problem,plan.strategy,plan.path_attempts,steps,options,
                      plan.questions,plan.estimators,notes,true)
end

# A rate callback may return zero for every outside exposure. Check the
# supported sources in the final pilot histories, including network priors.
# Two acquisitions need both an outside origin and the same local episode.
function _possible_introductions(fit, draw)
  h, p = draw.history, draw.parameters
  model = _draw_model(fit,h,p)
  previous = Set{EpisodeID}()
  found = Ref(false)
  _each_source(model,h,p) do child, logs
    any(pair -> first(pair) === nothing,logs) || return true
    if any(pair -> first(pair) !== nothing && first(pair) in previous,logs)
      found[] = true
      return false
    end
    for (source,_) in logs
      source === nothing || push!(previous,source)
    end
    return true
  end
  return found[]
end

"""
    tune_transmission([rng,] fit, [plan]; warmup=64, sweeps=128, max_pairs=2,
                      max_sources=2, max_cases=24, max_assignments=16,
                      source_proposals=4, min_present=..., threshold=0.25,
                      clock=:auto, people=nothing, min_correlation=0.3)

Start with a TNILM or PhyloILM `sampling_plan(fit)` or supply your own
plan, including a frozen plan from [`tune_sampler`](@ref). Run a private
pilot for each initialized chain. Return a frozen `plan`, the pilot
`diagnostics`, `moves`, `clock` regression and `seeds`. Production
chains, saved draws and their adaptation statistics stay untouched.

Keep broad moves and try reversing transmissions for up to `max_pairs`
pairs of people whose direction differs between chains. In a PhyloILM
also try shared parents versus two introductions. The general pair
move requires both alternatives for some pair in a final pilot history.
Use [`transmission_diagnostics`](@ref) to select up to
`max_pairs` fixed pairs for this move and `max_sources` individual
parents. A TNILM can already draw all parents independently given dates
and parameters. The pilot requires a contrast or source gap of at least
`threshold` and at least `min_present` occurrences per compared chain
(default 10% of sweeps, minimum two). These rules screen for disagreement.
Use dispersed starts and check fresh chains.

For each extra single-parent redraw in a PhyloILM, compare the current
source with up to `source_proposals` alternatives. With many infectious
contacts this bounds the number of alternative trees to score.
Use `source_proposals=0` to check every parent or `max_sources=0` to
skip these extra moves. See [`ResampleSources`](@ref).

If two chains favour different shared local parents, try a joint move
for up to `max_pairs` recipient pairs. Both parents must be eligible to
infect both recipients in at least one final pilot history. Up to
`max_assignments` combinations, add a joint Gibbs redraw. If all such
histories exceed this limit, add [`ChangeSharedSource`](@ref) to test
one parent at a time. Zero disables both additions. If the plan already
has a broad `ResampleSources()` update, skip extra single-parent draws
for these recipients. Always keep the original schedule. Every update
checks the current dates and eligibility.

For a graph clock named `clock` with a nonnegative prior support or
an absolute JC69 rate in a one-pass fit, try a
joint shift if the within-chain correlation between the log clock and the
mean movable acquisition date reaches `min_correlation` in magnitude.
Specify another positive clock parameter by name or use `clock=nothing`
to disable this. Optionally restrict clock shifts to selected `people`.
For tied one-pass dates or unbounded report windows the pilot reports
diagnostics and keeps the one-pass moves without adding graph proposals.
"""
function tune_transmission(rng::AbstractRNG, fit::MCMC{S,M}, plan::SamplingPlan=sampling_plan(fit);
                           warmup::Integer=64, sweeps::Integer=128, max_pairs::Integer=2,
                           max_sources::Integer=2, max_cases::Integer=24,
                           max_assignments::Integer=16, source_proposals::Integer=4,
                           min_present::Integer=max(2,cld(sweeps,10)), threshold::Real=0.25,
                           clock=:auto, people=nothing, min_correlation::Real=0.3) where {S,M}
  M === ILM && throw(ArgumentError("A transmission pilot requires retained sources"))
  _check_plan(fit, plan)
  isempty(fit.markov_chains) && throw(ArgumentError("Start the fit before running a transmission pilot"))
  warmup >= 0 && sweeps >= 2 || throw(ArgumentError("Use nonnegative warmup and at least two sweeps"))
  0 <= threshold <= 1 && 0 <= min_correlation <= 1 ||
    throw(ArgumentError("Use thresholds between zero and one"))
  min(max_cases,max_pairs,max_sources,max_assignments,source_proposals) >= 0 &&
    1 <= min_present <= sweeps ||
    throw(ArgumentError("Check the screening limits and minimum number of draws"))
  model = _model_only(fit)
  pilots = _pilot_copy.(fit.markov_chains)
  problem = _pilot_problem(model, pilots)
  problem === nothing && !(clock in (:auto,nothing)) &&
    throw(ArgumentError("Clock shifts require finite report windows and distinct dates"))
  pilot = problem === nothing ? nothing : _clock_pilot(problem, clock, people)
  people !== nothing && pilot === nothing && throw(ArgumentError("Selecting people requires an estimated clock"))
  initial = plan.frozen ? plan.moves : _pilot_steps(model, plan)
  seeds = [rand(rng, UInt64) for _ in pilots]
  streams = MersenneTwister.(seeds)
  adapt = !plan.frozen && warmup > 0
  for (stream, mc) in zip(streams,pilots)
    _pilot_sweep!(stream, mc, model, warmup, plan, initial, adapt, nothing)
    empty!(mc.stats)
  end
  steps = adapt ? _freeze_steps(model, plan, initial, pilots) : initial
  traces = [_TransmissionTrace() for _ in pilots]
  moments = [_ClockMoments() for _ in pilots]
  for i in eachindex(pilots)
    monitor = function (d)
      _record_links!(traces[i], length(traces[i].sweeps)+1, d)
      pilot === nothing || _record_clock!(moments[i], pilot, problem, d)
    end
    _pilot_sweep!(streams[i], pilots[i], model, sweeps, plan, steps, false, monitor)
  end
  tables = _link_tables(traces, max_cases, min_present)
  notes = copy(plan.notes)
  length(pilots) == 1 && push!(notes,"One pilot chain cannot identify disagreements between starts.")
  extra = ()
  if problem === nothing
    push!(notes,"Keep one-pass updates. Graph moves require finite report windows and distinct dates.")
  else
    extra = _direction_moves(tables.directions, problem.hidden, threshold, max_pairs, notes)
    if M === PhyloILM
      groups = _shared_moves(fit, pilots, tables.shared_parents, threshold, max_pairs,
                             max_assignments, notes, traces, min_present)
      targets = _targeted_links(tables, threshold, max_pairs, max_sources, groups,
                                steps, source_proposals)
      extra = (extra..., targets..., groups...)
      if maximum(tables.trace.acquisitions) >= 2
        if any(mc -> _possible_introductions(fit,mc.current),pilots)
          extra = (JointIntroductions(), extra...)
        else
          push!(notes,"No final pilot history supported both a shared parent and two outside sources for the same pair.")
        end
      end
    else
      push!(notes,"With no sequences a full source draw already samples all parents given the history.")
    end
  end
  clock_fit = pilot === nothing ? nothing : _learn_clock(moments, pilot, min_correlation)
  if clock_fit !== nothing
    if clock_fit.move === nothing
      push!(notes,"The pilot did not identify a joint date and clock shift.")
    else
      extra = (extra...,clock_fit.move)
    end
  end
  for move in extra
    push!(notes, "Pilot added " * _move_name(move) * ".")
  end
  push!(notes,"Pilot choices are frozen. Check introductions, parent switches and dates again in production.")
  result = _transmission_plan(plan, steps, extra, notes)
  return (plan=result, diagnostics=tables, moves=move_diagnostics((markov_chains=pilots,)),
          clock=clock_fit, seeds=seeds)
end

tune_transmission(fit::MCMC, args...; kwargs...) =
  tune_transmission(_default_rng(), fit, args...; kwargs...)
