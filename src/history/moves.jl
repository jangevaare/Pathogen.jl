"""
    UpdateParameters([update]; block=nothing, covariance=nothing)

Update the uncertain parameters in `block`, a tuple of prior names.
The default block includes every parameter with a prior. Propose from
the independent priors, or supply a positive definite covariance matrix
for a Gaussian random walk. `covariance=:prior` uses prior variances
to choose a starting covariance. Configure warmup with `adapt_until`
and `adapt_cov` in [`iterate!`](@ref).

Alternatively, supply a callback `update(rng, logdensity, current)` that
leaves the block conditional invariant. The vector follows block order.
The sampler reuses exposure totals across probes of declared
[`RateFormula`](@ref) variables. It rebuilds the affected terms after
an accepted path edit and replays changes to other rate inputs.
"""
struct UpdateParameters{F,B,C}
  update::F
  block::B
  covariance::C
end

function UpdateParameters(update=nothing; block=nothing, covariance=nothing)
  names = block isa Symbol ? (block,) : block === nothing ? nothing : Tuple(block)
  names === nothing || (!isempty(names) && all(k -> k isa Symbol, names) && allunique(names)) ||
    throw(ArgumentError("Supply distinct parameter names in a nonempty block"))
  if covariance !== nothing
    update === nothing || throw(ArgumentError("Choose a callback or a Gaussian proposal"))
    if covariance !== :prior
      covariance isa AbstractMatrix || throw(ArgumentError("Use a covariance matrix or :prior"))
      covariance = Matrix{Float64}(covariance)
      all(isfinite, covariance) && isposdef(covariance) ||
        throw(ArgumentError("Proposal covariance must be finite and positive definite"))
    end
  end
  return UpdateParameters(update, names, covariance)
end

function _block_priors(move, priors)
  names = move.block
  names === nothing && return priors
  all(k -> haskey(priors, k), names) || throw(ArgumentError("Each updated parameter needs a prior"))
  return NamedTuple{names}(map(k -> getproperty(priors, k), names))
end

function _block_covariance(move, priors)
  all(d -> d isa ContinuousUnivariateDistribution, values(priors)) ||
    throw(ArgumentError("Use a separate prior proposal without a covariance for discrete parameters"))
  n = length(priors)
  if move.covariance === :prior
    variances = [var(d) / (10 * n) for d in values(priors)]
    all(x -> isfinite(x) && x > 0, variances) ||
      throw(ArgumentError("Supply a covariance matrix for priors without finite positive variance"))
    return Matrix(Diagonal(variances))
  end
  size(move.covariance) == (n, n) || throw(DimensionMismatch("Check the block covariance dimensions"))
  return move.covariance
end

"""
    ShiftEventTime(width; scan=:single)

Propose a centred Gaussian change with standard deviation `width` to a
random movable date. An exact duration links the two dates into one
group. Pinned dates stay fixed. For `n` groups, `scan=:batch` visits
`ceil(sqrt(n))` distinct groups and `scan=:pass` visits all of them in
random order. Decide on each change before trying the next. Keep event
identities, within-person order and any stored parents. This move alone
cannot change infection status or event count.
"""
struct ShiftEventTime
  width::Float64
  scan::Symbol
  function ShiftEventTime(width::Real; scan=:single)
    0 < Float64(width) < Inf || throw(ArgumentError("Use a positive finite width"))
    scan in (:single,:batch,:pass) || throw(ArgumentError("Choose :single, :batch or :pass"))
    return new(width,scan)
  end
end

_move_name(m::ShiftEventTime) = "ShiftEventTime($(m.width), scan=$(m.scan))"

"""
    ResampleSources(; proposals=0)
    ResampleSources(person; episode=1, proposals=0)
    ResampleSources((i,j,...); episodes=(1,1,...), max_assignments=64)
    ResampleSources((i,j); episodes=(1,1), proposals=k)
    ResampleSources(:all; max_assignments=64)

Draw all parents in a TNILM. Without a network prior, each source's
probability is its share of the total hazard at acquisition, including
external pressure. See
[Kenah, Lipsitch and Robins (2008)](https://doi.org/10.1016/j.mbs.2008.02.007).
With sequence evidence, select one child uniformly, score all its
possible parents and draw from their conditional distribution holding
the other links fixed.

Specify a person and acquisition number to redraw that parent alone.
When many parents are possible, set `proposals=k` to compare the current
one with at most `k` others per step. This is a Gibbs update with
auxiliary draws. Each proposal has an equal chance of using the epidemic
source probabilities or choosing uniformly. Repeated proposals count
with multiplicity. The update corrects for how sources were proposed.
It may leave the current parent in place for many sweeps. The update
draws directly from the full conditional if `proposals=0` (the default),
there are at most `k+1` eligible parents, or the fit has no sequences.

For a small group, give a tuple of people and optionally their follow-up
acquisition numbers. The group can include two episodes of the same
person. Use `:all` for all acquisitions. Draw the selected sources
jointly by summing over their possible assignments at the current
dates and parameters. With sequences this can move a whole cluster
between alternative parents.

For two acquisitions, specify `proposals=k` in place of `max_assignments`
to check at most `k+1` pairs. If there are more pairs, retain the
current one and propose `k` alternatives. Each proposal has an equal
chance to try a shared local source or to propose the two parents
independently as above. When there is no common local source only
the independent proposal applies. The weights account for both ways
of proposing a pair. Without sequences, draw both parents directly.

The sampled updates use iterated sampling–importance–resampling.
[Cardoso et al. (2022)](https://arxiv.org/abs/2207.06364) explain why
resampling from the weighted candidates, including the current choice,
is a Gibbs update. See the [calculation for two recipients](@ref "Why can we sample just a few pairs?").

A missing acquisition or exceeding the limit on an exact group
leaves the state unchanged. Keep regular updates for the rest of
the roster and for histories where the group update cannot run.
The limit never removes a positive rate. A group can also be used
as the `source_block` in [`annealed_smc`](@ref). Exact blocks work
inside [`ConditionalPath`](@ref) and [`ResamplePath`](@ref) as well.
"""
struct ResampleSources
  children::Union{Nothing,Tuple{Vararg{Tuple{Int,Int}}}}
  max_assignments::Int
  proposals::Int

  function ResampleSources(; proposals::Integer=0)
    proposals >= 0 || throw(ArgumentError("Use a nonnegative number of source proposals"))
    return new(nothing,0,Int(proposals))
  end
  function ResampleSources(person::Integer; episode::Integer=1, proposals::Integer=0)
    person > 0 && episode > 0 || throw(ArgumentError("Use positive person and episode indices"))
    proposals >= 0 || throw(ArgumentError("Use a nonnegative number of source proposals"))
    return new(((Int(person),Int(episode)),),typemax(Int),Int(proposals))
  end
  function ResampleSources(people::Tuple; episodes=ntuple(i -> 1,length(people)),
                           max_assignments::Union{Nothing,Integer}=nothing, proposals::Integer=0)
    length(people) >= 2 && episodes isa Tuple && length(episodes) == length(people) &&
      all(i -> i isa Integer && i > 0,people) && all(i -> i isa Integer && i > 0,episodes) ||
      throw(ArgumentError("Supply two or more people and a positive acquisition number for each"))
    children = Tuple(zip(Int.(people),Int.(episodes)))
    allunique(children) || throw(ArgumentError("Choose distinct acquisitions"))
    if !iszero(proposals)
      length(children) == 2 && 0 < proposals < typemax(Int) ||
        throw(ArgumentError("Use positive proposals for a pair of acquisitions"))
      max_assignments === nothing || throw(ArgumentError("Choose proposals or max_assignments"))
      return new(children,Int(proposals)+1,Int(proposals))
    end
    limit = max_assignments === nothing ? 64 : max_assignments
    limit > 0 || throw(ArgumentError("Use a positive limit on assignments"))
    return new(children,Int(limit),0)
  end
  function ResampleSources(group::Symbol; max_assignments::Integer=64)
    group === :all && max_assignments > 0 ||
      throw(ArgumentError("Use :all and a positive limit on assignments"))
    return new((),Int(max_assignments),0)
  end
end

function _move_name(move::ResampleSources)
  children = move.children
  budget = move.proposals == 0 ? "" : "proposals=$(move.proposals)"
  if children === nothing
    return isempty(budget) ? "ResampleSources" : "ResampleSources($budget)"
  elseif length(children) == 1
    i, k = first(children)
    suffix = isempty(budget) ? "" : ", $budget"
    return "ResampleSources($i, episode=$k$suffix)"
  end
  label = isempty(children) ? ":all" : "$(first.(children)), episodes=$(last.(children))"
  isempty(budget) && (budget = "max_assignments=$(move.max_assignments)")
  return "ResampleSources($label, $budget)"
end

"""
    ResamplePath(; source_block=nothing)

Uniformly select one of the fixed `hidden` roster indices. Simulate its
entire path with all other paths held fixed. Metropolis correction uses
both proposal densities and the change in every person's risk. This can
change the number of events, including to or from zero. A forward draw
cannot move a path with exact date constraints. Use [`ConditionalPath`](@ref)
for those people.

[Fintzi et al. (2017)](https://doi.org/10.1080/10618600.2017.1328365)
used prevalence observations to propose individual paths. Here the
forward simulation uses the epidemic rates and the acceptance step
accounts for the observations.

In a PhyloILM, use `source_block=ResampleSources((i,j))` to integrate
selected parents during this update. See [`ConditionalPath`](@ref).
"""
struct ResamplePath
  source_block::Union{Nothing,ResampleSources}
  ResamplePath(; source_block=nothing) = new(_selected_block(source_block))
end

function _path_name(move)
  label = string(nameof(typeof(move)))
  group = move.source_block
  return group === nothing ? label : label * "(source_block=" * _move_name(group) * ")"
end
_move_name(move::ResamplePath) = _path_name(move)

"""
    WithSources(move)

For a conventional ILM with decomposed hazards, draw a temporary network
given the current dates and rates. Use each source's share of the hazard
at acquisition, as in [Angevaare et al. (2022, eq. 2)](https://doi.org/10.18637/jss.v104.i04).
Apply a joint move such as `WithSources(ReverseTransmission())` and
discard the links before returning. Use [`TNILM`](@ref) to retain them.
"""
struct WithSources{T}
  move::T
end

# An outcome describes the requested step, separately from a subsequent
# conditional redraw of links. A Gibbs step can draw the current state.
function _outcome(work, state, outcome; commit=outcome === :accepted)
  work.outcome = outcome
  _finish_genetic_proposal!(work.genetics, commit)
  return state
end
_accepted(work, state) = _outcome(work, state, :accepted)
_rejected(work, state) = _outcome(work, state, :rejected)
_infeasible(work, state) = _outcome(work, state, :infeasible)
# A user extension returns a complete state. That alone cannot tell us
# whether it attempted a Metropolis proposal, accepted one or drew directly.
_move_kind(move, problem) = :callback
_move_kind(::Union{ResamplePath,ShiftEventTime}, problem) = :mh
_move_kind(::ResampleSources, problem) = :gibbs
_move_kind(move::WithSources, problem) = _move_kind(move.move, problem)
_move_kind(move::UpdateParameters, problem) = move.update === nothing ? :mh : :callback

function _accept_edit(rng, work, problem, draw, edit, logcorrection)
  result = _joint_edit(work, problem, draw, edit)
  result === nothing && return _infeasible(work, draw)
  proposed, ratio = result
  log(rand(rng)) < ratio + logcorrection || return _rejected(work, draw)
  return _accepted(work, proposed)
end

function _accept_edit(rng, work, problem, draw, h, links, logcorrection)
  state = h === nothing ? nothing : EpidemicState(h, links, draw.parameters)
  return _accept_edit(rng, work, problem, draw, state, logcorrection)
end

# A forward path already includes every focal jump and waiting time.
# Only the effects on the other people survive in this epidemic ratio.
# For extreme rates, subtract before rounding either log density.
function _forward_difference(work,m,h,proposed,p,i,epidemic)
  length(m.initial) == 1 && return 0.0
  reverse = _path_logdensity!(work,m,h,p,i)
  forward = _path_logdensity!(work,m,proposed,p,i)
  if _wide_replay(reverse) || _wide_replay(forward)
    others(path) = _path_logdensity!(work,m,path,p;accumulator=_ExactRate) -
                   _path_logdensity!(work,m,path,p,i;accumulator=_ExactRate)
    return Float64(others(proposed) - others(h))
  end
  return epidemic + (reverse - forward)
end

# The proposal sees no links. For a genetic fit, propose assignments
# from their epidemic weights or integrate the selected assignments.
function _path_accept(rng, work, problem, draw, proposed, correction::Real;
                      conditional=false, forward_person=0, source_block=nothing)
  m, p = problem.model, draw.parameters
  change = isfinite(correction) ? _propose_edit(work, problem, draw, proposed) : nothing
  if change === nothing
    source_block === nothing || return _integrated_path(rng,work,problem,draw,nothing,0.,source_block)
    return _infeasible(work, _after_collapse(rng, m, draw))
  end
  # Uniformization is reversible for the epidemic and visit factors.
  # Cancel its epidemic ratio exactly, including in a genetic fit.
  if conditional
    # With delayed reports alone, the edit already computed the
    # remaining difference, including any wide-precision correction.
    ratio = problem.law isa DelayedReports ? change.observation :
      _observation_difference(problem, draw.history, p, proposed, p; skip_visits=true)
  else
    epidemic = forward_person == 0 ? change.epidemic :
      _forward_difference(work,m,draw.history,proposed,p,forward_person,change.epidemic)
    ratio = epidemic + correction + change.observation
  end
  if m isa EpidemicModel{PhyloILM}
    candidate = _propose_sources(rng, m, proposed, p, change.score, _genetic_cache(work, m, draw))
    if source_block !== nothing
      return _integrated_path(rng,work,problem,draw,candidate,ratio,source_block)
    end
    isfinite(sum(candidate.score)) || return _infeasible(work, draw)
    ratio += _genetic_difference(problem, candidate.score.genetic, draw.score.genetic)
    return log(rand(rng)) < ratio ? _accepted(work, candidate) : _rejected(work, draw)
  end
  if log(rand(rng)) < ratio
    return _accepted(work, _restore_sources(rng, m, proposed, p, change.score))
  end
  return _rejected(work, _after_collapse(rng, m, draw))
end

"""
    apply_move(rng, move, problem, draw, workspace) -> HistoryDraw

Extend this function to compose a complete invariant transition with the
built-in moves. Treat problem and draw as read-only. Workspace contents
may be overwritten and are never part of the accepted state. Return a
supported state with a fresh score and, in a TN-ILM, all source links.
Preserve fixed paths and any explicit jump bound on hidden paths.
If the move can change how many events person `i` has, define
`Pathogen.updates_path(move::MyMove, i, pinned)` for [`infer`](@ref).
Return true with `pinned=true` only if the move preserves exact dates.
The default is false. Supply [`supports_tempering`](@ref) separately
for moves valid across sequence powers.
[`move_diagnostics`](@ref) reports extensions as callbacks, counting
attempts and actual changes without inferring a Metropolis acceptance rate.
"""
apply_move(rng, move::ResamplePath, problem, draw, work) =
  _selected_path(rng, move, problem, draw, work, 0)

function _selected_path(rng, move::ResamplePath, problem, draw, work, person)
  problem.model.conditioning === :fixed ||
    throw(ArgumentError("ResamplePath requires fixed follow-up"))
  m, h, p = problem.model, draw.history, draw.parameters
  block = _path_source_block(m, move.source_block)
  isempty(problem.hidden) && return _path_accept(rng, work, problem, draw, nothing, 0.; source_block=block)
  i = person == 0 ? rand(rng, problem.hidden) : person
  proposed = _propagate(rng, work, m, p, problem.nmax, i, h; fitting=true)
  # The fixed person-selection probability cancels. Jump times are
  # already ordered and marks discrete, so no Jacobian is needed.
  return _path_accept(rng, work, problem, draw, proposed, 0.; forward_person=i, source_block=block)
end

function _parameter_state(rng,problem,draw,q,score,links)
  links === nothing && return _restore_sources(rng,problem.model,draw.history,q,score)
  return HistoryDraw(draw.history,q,links,score)
end

function apply_move(rng, move::UpdateParameters, problem, draw, work)
  priors = _block_priors(move, problem.priors)
  isempty(priors) && return _infeasible(work, draw)
  m, p = problem.model, draw.parameters
  links = m isa EpidemicModel{PhyloILM} ? draw.sources : nothing
  function evaluate(x)
    x isa AbstractVector{<:Real} || throw(ArgumentError("Expected a numeric parameter vector"))
    q = _parameters_from_vector(p, priors, x)
    return q, _propose_edit(work,problem,draw,draw.history,q,links)
  end

  if move.update === nothing
    if move.covariance === nothing
      x = [rand(rng, prior) for prior in values(priors)]
    else
      Σ = _block_covariance(move, priors)
      x = _parameter_vector(p, priors) + cholesky(Σ).L * randn(rng, length(priors))
    end
    q, change = evaluate(x)
    change === nothing && return _infeasible(work, _after_collapse(rng, m, draw))
    # Independent prior draws cancel the changed prior terms. A symmetric
    # random walk leaves them in the target. With sequence evidence the
    # parents stay fixed and their probabilities can change with q.
    ratio = _target_difference(problem,change,draw.score;include_prior=move.covariance !== nothing,
                               include_sources=links !== nothing)
    log(rand(rng)) < ratio || return _rejected(work, _after_collapse(rng, m, draw))
  else
    function target(x)
      q, change = evaluate(x)
      change === nothing && return -Inf
      score = change.score
      (_wide_replay(draw.score.epidemic) || _wide_replay(draw.score.observation)) ||
        return logtarget(problem, score)
      # Subtract a fixed reference throughout the callback, including
      # its evaluation of the current parameter vector.
      return change.epidemic + change.observation + score.prior + score.source +
             _sequence_term(problem.target,score.genetic)
    end
    x = move.update(rng, target, _parameter_vector(p, priors))
    # The returned point can differ from the callback's last probe.
    q, change = evaluate(x)
    change === nothing && throw(ArgumentError("risk_update returned unsupported parameters"))
  end
  return _accepted(work, _parameter_state(rng,problem,draw,q,change.score,links))
end

function _time_edit(h, e, time)
  h.window[1] < time <= h.window[2] || return nothing
  for other in h
    other.id == e.id && continue
    # Neither direction may create a tie. Splitting an existing tie
    # would leave the reverse displacement outside proposal support.
    (time == other.time || e.time == other.time) && return nothing
    if other.individual == e.individual && (other.time < time) != (other.time < e.time)
      return nothing
    end
  end
  return _retime(h, Retime(e, time))
end

# A group has one free time. For example, with exactly two latent days,
# moving exposure always moves onset. Use one stable event ID per group.
# Select using evidence alone. A date that currently has little room to
# move is still eligible, just as it would be in the reverse direction.
function _date_groups(problem, h)
  _unordered_dates(problem) === nothing || return Event[]
  linked = Dict{Int,Int}()
  function representative(id)
    while haskey(linked,id)
      id = linked[id]
    end
    return id
  end
  for rule in _durations(problem.constraints)
    rule.lower == rule.upper || continue
    a,b = _duration_events(h,rule)
    left,right = minmax(representative(a.id),representative(b.id))
    left == right || (linked[right] = left)
  end
  fixed = Set{Int}()
  for w in problem.constraints.windows
    w.lower == w.upper || continue
    event = _occurrence_event(h,w)
    push!(fixed,representative(event.id))
  end
  hidden = Set(problem.hidden)
  return [e for e in h if e.individual in hidden && !haskey(linked,e.id) && !(e.id in fixed)]
end

function _date_attempts(scan,n)
  scan === :single && return min(n,1)
  scan === :batch && return ceil(Int,sqrt(n))
  return n
end

# A prefix of a uniform shuffle chooses k distinct groups. Its probability
# is 1/(n * (n-1) * ... * (n-k+1)), the same for the reversed order.
# Each symmetric proposal is accepted separately, against the most recent
# history. Unvisited groups keep their original event IDs and times.
function _move_dates(rng,move,problem,draw,work,stats)
  started = time_ns()
  groups = _date_groups(problem,draw.history)
  n = length(groups)
  n == 0 && return _infeasible(work,draw)
  for i in 1:_date_attempts(move.scan,n)
    j = rand(rng,i:n)
    groups[i],groups[j] = groups[j],groups[i]
    proposed = _shift_dates(problem,draw.history,groups[i],move.width*randn(rng))
    state = _accept_edit(rng,work,problem,draw,proposed,draw.sources,0.0)
    if stats !== nothing
      if _has_case_roster(problem) || problem.model.conditioning === :first_event
        stats.attempted_dates === nothing && (stats.attempted_dates = Set{Int}())
        push!(stats.attempted_dates,groups[i].id)
      end
      _count_move!(stats,work.outcome,_state_changed(draw,state),started)
      started = time_ns()
    end
    draw = state
  end
  return draw
end

apply_move(rng,move::ShiftEventTime,problem,draw,work) =
  _move_dates(rng,move,problem,draw,work,nothing)

# Count attempted dates individually even when one sweep covers the roster.
_apply_step(rng,move::ShiftEventTime,step,problem,draw,work,interval) =
  _move_dates(rng,move,problem,draw,work,step.stats)

"""
    SwapPaths()

Choose two hidden roster indices independently and uniformly. For two
distinct people with the same initial state, exchange their entire paths,
including their event times. Recompute the marginal target and restore
sources if needed. This symmetric move can change case order while
preserving the population's unordered event times.

With three or more cases in `UnorderedCaseDates`, half of proposals
instead shuffle all case assignments uniformly. This can cross between
orders that no sequence of supported pair exchanges connects.
"""
struct SwapPaths end
_move_kind(::SwapPaths, problem) = :mh

function _exchange(h, i, j)
  (i == j || h.initial[i] != h.initial[j]) && return nothing
  path(a,b) = [Event(e.id,b,e.transition,e.time) for e in events_for(h, a)]
  return _edited_history(h, Dict{Int,Float64}(), Dict(i => path(j,i), j => path(i,j)))
end

function apply_move(rng, ::SwapPaths, problem, draw, work)
  m, h, p = problem.model, draw.history, draw.parameters
  isempty(problem.hidden) && return _infeasible(work, _after_collapse(rng, m, draw))
  cases = _unordered_dates(problem)
  if cases !== nothing && length(cases.people) > 2 && rand(rng,Bool)
    # Each assignment has probability 1/n! in either direction. Retain
    # the event IDs just as in a pair exchange.
    paths = Dict(i => [Event(e.id,i,e.transition,e.time)]
                 for (i,e) in zip(shuffle(rng,cases.people),h))
    proposed = _edited_history(h,Dict{Int,Float64}(),paths)
    return _path_accept(rng,work,problem,draw,proposed,0.0)
  end
  i, j = rand(rng, problem.hidden), rand(rng, problem.hidden)
  return _path_accept(rng, work, problem, draw, _exchange(h, i, j), 0.0)
end

# An exact latent period leaves one free date.
# The proposal is symmetric and the change of coordinate has unit slope.
function _shift_dates(problem, history, selected, displacement)
  dates = Dict(selected.id => selected.time + displacement)
  for pass in 1:length(_durations(problem.constraints))
    count = length(dates)
    for rule in _durations(problem.constraints)
      rule.individual == selected.individual && rule.lower == rule.upper || continue
      start, stop = _duration_events(history, rule)
      if haskey(dates, start.id)
        dates[stop.id] = dates[start.id] + rule.lower
      elseif haskey(dates, stop.id)
        dates[start.id] = dates[stop.id] - rule.lower
      end
    end
    length(dates) == count && break
  end
  length(dates) == 1 && return _time_edit(history, selected, dates[selected.id])
  # Reject a split or a new tie with another group. A reverse move
  # could otherwise have zero probability. Preserve each person's order.
  previous = -Inf
  original = Set(event.time for event in history if haskey(dates,event.id))
  for event in history
    if !haskey(dates,event.id)
      (event.time in original || event.time in values(dates)) && return nothing
    end
    event.individual == selected.individual || continue
    next = get(dates,event.id,event.time)
    previous <= next || return nothing
    previous = next
  end
  return _edited_history(history, dates, Dict{Int,Vector{Event}}())
end
