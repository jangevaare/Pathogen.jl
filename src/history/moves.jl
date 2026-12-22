"""
    ResamplePath()

Uniformly select one of the fixed `hidden` roster indices. Simulate its
entire path with all other paths held fixed. Metropolis correction uses
both proposal densities and the change in every person's risk. This can
change the number of events, including to or from zero. A forward draw
cannot move a path with exact date constraints. Use [`ConditionalPath`](@ref)
for those people.
"""
struct ResamplePath end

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
    ShiftEventTime(width)

Move one uniformly selected event of a hidden person by a centered
Gaussian increment of standard deviation `width`. Keep the same event
identities, within-person order and, in a joint chain, source assignments.
This move alone cannot change infection status or event count.
"""
struct ShiftEventTime
  width::Float64
  function ShiftEventTime(width::Real)
    isfinite(width) && width > 0 || throw(ArgumentError("Use a positive finite width"))
    return new(width)
  end
end

"""
    ResampleSources(; proposals=0)
    ResampleSources(person; episode=1, proposals=0)
    ResampleSources((i,j,...); episodes=(1,1,...), max_assignments=64)
    ResampleSources((i,j); episodes=(1,1), proposals=k)
    ResampleSources(:all; max_assignments=64)

Draw all parents in a TNILM. With sequence evidence select one child
uniformly, score all its possible parents and draw from their conditional
distribution holding the other links fixed.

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

A missing acquisition or exceeding the limit on an exact group
leaves the state unchanged. Keep regular updates for the rest of
the roster and for histories where the group update cannot run.
The limit never removes a positive rate. A group can also be used
as the `source_block` in [`annealed_smc`](@ref).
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
    WithSources(move)

Temporarily draw sources for a decomposable conventional ILM, apply a
joint invariant transition and discard the sources before returning.
"""
struct WithSources{T}
  move::T
end

# An outcome describes the requested step, separately from a subsequent
# conditional redraw of links. A Gibbs step can draw the current state.
function _outcome(work, state, outcome)
  work.outcome = outcome
  _finish_genetic_proposal!(work.genetics, outcome === :accepted)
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

function _propose_edit(work, problem, draw, h)
  _allowed_path(problem, h) || return nothing
  if problem.model.conditioning === :legacy
    _same_marks(draw.history, h) || return nothing
  end
  change = _edit_score!(work, problem, draw, h)
  change === nothing && return nothing
  _supported(problem, h, draw.parameters, change.score) || return nothing
  return change
end

# Check every component of an edit with specified parents. A proposal
# never mutates the current state or installs its scratch data on rejection.
function _joint_edit(work, problem, draw, h, links)
  change = _propose_edit(work, problem, draw, h)
  change === nothing && return nothing
  p = draw.parameters
  m = problem.model
  joint = _joint_score(m, h, p, links, change.score, _genetic_cache(work, m, draw))
  isfinite(sum(joint)) || return nothing
  ratio = _target_difference(problem, joint, draw.score; epidemic=change.epidemic,
                             observation=change.observation)
  return HistoryDraw(h, p, links, joint), ratio
end

function _rescore(work, problem, draw, h, links=draw.sources)
  result = _joint_edit(work, problem, draw, h, links)
  return result === nothing ? nothing : first(result)
end

function _accept_edit(rng, work, problem, draw, h, links, logcorrection)
  result = _joint_edit(work, problem, draw, h, links)
  result === nothing && return _infeasible(work, draw)
  proposed, ratio = result
  log(rand(rng)) < ratio + logcorrection || return _rejected(work, draw)
  return _accepted(work, proposed)
end

# In a marginal update, the conditional distribution of TN links is
# restored on *both* branches. Genetic evidence prohibits this redraw.
function _restore(rng, m, draw)
  return m isa EpidemicModel{TNILM} ?
    _complete(rng, m, draw.history, draw.parameters, draw.score) : draw
end

# The path proposal sees no links. With genetic data it proposes all
# assignments from the normalized epidemic weights in each direction.
# Exactly those joint source terms cancel. The genetic likelihood remains.
function _path_accept(rng, work, problem, draw, proposed, logcorrection; conditional=false)
  m, p, old = problem.model, draw.parameters, draw.score
  change = _propose_edit(work, problem, draw, proposed)
  change === nothing && return _infeasible(work, _restore(rng, m, draw))
  score = change.score
  correction = logcorrection isa Real ? logcorrection : logcorrection()
  isfinite(correction) || return _infeasible(work, _restore(rng, m, draw))
  if m isa EpidemicModel{PhyloILM}
    candidate = _complete(rng, m, proposed, p, score, _genetic_cache(work, m, draw))
    isfinite(sum(candidate.score)) || return _infeasible(work, draw)
    score = candidate.score
  end
  # Uniformization is reversible for the epidemic and visit factors.
  # Cancel its epidemic ratio exactly, including in a genetic fit.
  if conditional
    ratio = _observation_difference(problem, draw.history, p, proposed, p; skip_visits=true)
  else
    ratio = change.epidemic + correction + change.observation
  end
  ratio += _genetic_difference(problem, score.genetic, old.genetic)
  if log(rand(rng)) < ratio
    state = m isa EpidemicModel{PhyloILM} ? candidate : _complete(rng, m, proposed, p, score)
    return _accepted(work, state)
  end
  return _rejected(work, _restore(rng, m, draw))
end

"""
    apply_move(rng, move, problem, draw, workspace) -> HistoryDraw

Extend this function to compose a complete invariant transition with the
built-in moves. Treat problem and draw as read-only. Workspace contents
may be overwritten and are never part of the accepted state. Return a
supported state with a fresh score and, in a TN-ILM, all source links.
Preserve fixed paths and any explicit jump bound on hidden paths.
[`move_diagnostics`](@ref) reports extensions as callbacks, counting
attempts and actual changes without inferring a Metropolis acceptance rate.
"""
function apply_move(rng, ::ResamplePath, problem, draw, work)
  problem.model.conditioning === :fixed ||
    throw(ArgumentError("ResamplePath requires fixed follow-up"))
  m, h, p = problem.model, draw.history, draw.parameters
  isempty(problem.hidden) && return _infeasible(work, _restore(rng, m, draw))
  i = rand(rng, problem.hidden)
  proposed = _propagate(rng, work, m, p, problem.nmax, i, h; fitting=true)
  # The fixed person-selection probability cancels. Jump times are
  # already ordered and marks discrete, so no Jacobian is needed.
  function correction()
    forward = _path_logdensity!(work, m, proposed, p, i)
    reverse = _path_logdensity!(work, m, h, p, i)
    return reverse - forward
  end
  return _path_accept(rng, work, problem, draw, proposed, correction)
end

function _parameter_score(work, problem, draw, q)
  h = draw.history
  score = _reuse_candidate(work, problem, draw, q)
  score === nothing && return nothing
  if problem.model isa EpidemicModel{PhyloILM}
    m = problem.model
    score = _joint_score(m, h, q, draw.sources, score, _genetic_cache(work, m, draw))
    isfinite(sum(score)) || return nothing
  end
  return score
end

function _parameter_state(rng, problem, draw, q, score)
  if problem.model isa EpidemicModel{PhyloILM}
    return HistoryDraw(draw.history, q, draw.sources, score)
  end
  return _complete(rng, problem.model, draw.history, q, score)
end

function apply_move(rng, move::UpdateParameters, problem, draw, work)
  priors = _block_priors(move, problem.priors)
  isempty(priors) && return _infeasible(work, draw)
  m, p = problem.model, draw.parameters
  function evaluate(x)
    x isa AbstractVector{<:Real} || throw(ArgumentError("Expected a numeric parameter vector"))
    q = _parameters_from_vector(p, priors, x)
    return q, _parameter_score(work, problem, draw, q)
  end

  if move.update === nothing
    if move.covariance === nothing
      x = [rand(rng, prior) for prior in values(priors)]
    else
      Σ = _block_covariance(move, priors)
      x = _parameter_vector(p, priors) + cholesky(Σ).L * randn(rng, length(priors))
    end
    q, score = evaluate(x)
    score === nothing && return _infeasible(work, _restore(rng, m, draw))
    # Independent prior draws cancel the changed prior terms. A symmetric
    # random walk leaves them in the target. With sequence evidence the
    # parents stay fixed and their probabilities can change with q.
    old = draw.score
    ratio = _epidemic_difference(work, m, draw.history, p, old.epidemic,
                                 draw.history, q, score.epidemic)
    ratio += _observation_change(problem, draw, draw.history, q, score.observation)
    move.covariance === nothing || (ratio += score.prior - old.prior)
    if m isa EpidemicModel{PhyloILM}
      ratio += (score.source - old.source) + _genetic_difference(problem, score.genetic, old.genetic)
    end
    log(rand(rng)) < ratio || return _rejected(work, _restore(rng, m, draw))
  else
    function target(x)
      q, score = evaluate(x)
      score === nothing && return -Inf
      (_wide_replay(draw.score.epidemic) || _wide_replay(draw.score.observation)) ||
        return logtarget(problem, score)
      # Subtract a fixed reference throughout the callback, including
      # its evaluation of the current parameter vector.
      change = _epidemic_difference(work, m, draw.history, p, draw.score.epidemic,
                                    draw.history, q, score.epidemic)
      change += _observation_change(problem, draw, draw.history, q, score.observation)
      return change + score.prior + score.source + _sequence_term(problem.target, score.genetic)
    end
    x = move.update(rng, target, _parameter_vector(p, priors))
    # The returned point can differ from the callback's last probe.
    q, score = evaluate(x)
    score === nothing && throw(ArgumentError("risk_update returned unsupported parameters"))
  end
  return _accepted(work, _parameter_state(rng, problem, draw, q, score))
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
  return retime(h, e.id, time)
end

function apply_move(rng, move::ShiftEventTime, problem, draw, work)
  h = draw.history
  options = [e for e in h if e.individual in problem.hidden]
  isempty(options) && return _infeasible(work, draw)
  e = rand(rng, options)
  hnew = _time_edit(h, e, e.time + move.width * randn(rng))
  return _accept_edit(rng, work, problem, draw, hnew, draw.sources, 0.0)
end

function apply_move(rng, move::ResampleSources, problem, draw, work)
  draw.sources === nothing && throw(ArgumentError("ResampleSources requires TNILM or PhyloILM"))
  m = problem.model
  if move.children === nothing
    m isa EpidemicModel{TNILM} && return _accepted(work, _restore(rng, m, draw))
    isempty(draw.sources) && return _infeasible(work, draw)
    index = rand(rng, eachindex(draw.sources))
  elseif length(move.children) == 1
    i, ordinal = first(move.children)
    i <= individuals(draw.history) || throw(ArgumentError("Child index outside the roster"))
    e = _acquired_event(draw.history, i, ordinal)
    e === nothing && return _infeasible(work, draw)
    index = findfirst(t -> t.child.id == e.id, draw.sources)
  else
    cache = _genetic_cache(work, m, draw)
    if move.proposals > 0 && m isa EpidemicModel{TNILM}
      return _draw_pair_directly(rng,move,m,draw,work)
    end
    block = _source_table(move, m, draw, cache; rng=rng)
    block === nothing && return _infeasible(work, draw)
    return _accepted(work, _draw_assignment(rng, block, draw, m, problem.target.power, cache))
  end
  cache = _genetic_cache(work, m, draw)
  state = _resample_parent(rng, m, draw, cache, problem.target, index, move.proposals)
  return _accepted(work, state)
end

function apply_move(rng, step::WithSources, problem, draw, work)
  draw.sources === nothing || throw(ArgumentError("WithSources needs a conventional ILM"))
  m = problem.model
  joint = EpidemicModel(TNILM, m.graph, m.population, m.initial, m.window, m.rates; changes=m.changes,
                        conditioning=m.conditioning)
  spec = InferenceProblem(joint, problem.law, problem.data, problem.parameters, problem.priors,
                        problem.hidden, problem.nmax, problem.constraints, (), problem.observation_index)
  state = _complete(rng, joint, draw.history, draw.parameters, draw.score)
  result = apply_move(rng, step.move, spec, state, work)
  return _complete(rng, m, result.history, result.parameters, result.score)
end

"""
    SwapPaths()

Choose two hidden roster indices independently and uniformly. For two
distinct people with the same initial state, exchange their entire paths,
including their event times. Recompute the marginal target and restore
sources if needed. This symmetric move can change case order while
preserving the population's unordered event times.
"""
struct SwapPaths end
_move_kind(::SwapPaths, problem) = :mh

function _exchange(h, i, j)
  (i == j || h.initial[i] != h.initial[j]) && return nothing
  events = copy(h.events)
  for k in eachindex(events)
    e = events[k]
    who = e.individual
    if who == i || who == j
      events[k] = Event(e.id, who == i ? j : i, e.transition, e.time)
    end
  end
  return _with_events(h, events)
end

function apply_move(rng, ::SwapPaths, problem, draw, work)
  m, h, p = problem.model, draw.history, draw.parameters
  isempty(problem.hidden) && return _infeasible(work, _restore(rng, m, draw))
  i, j = rand(rng, problem.hidden), rand(rng, problem.hidden)
  return _path_accept(rng, work, problem, draw, _exchange(h, i, j), 0.0)
end
