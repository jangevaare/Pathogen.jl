# A proposal can change the path, its parameters, its links, or any
# combination. Reuse fixed factors only when their inputs are unchanged.
# This calculation is independent of how the move selected the edit.
function _propose_edit(work, problem, draw, h, q=draw.parameters)
  h === nothing && return nothing
  m, old, p = problem.model, draw.history, draw.parameters
  if q !== p && problem.priors isa NamedTuple
    # Never let a joint edit change a fixed input or introduce an
    # unmodelled parameter alongside the coordinates with priors.
    # Both dispatch and signed bit patterns can matter to a callback.
    typeof(q) === typeof(p) || return nothing
    for k in keys(p)
      haskey(problem.priors, k) || getproperty(q,k) === getproperty(p,k) || return nothing
    end
  end
  if h !== old
    _check_history(m, h)
    _allowed_path(problem, h) && _matches_template(problem, old, h) || return nothing
    if q === p
      change = _edit_score!(work, problem, draw, h)
      change === nothing && return nothing
      return _supported(problem, h, p, change.score) ? change : nothing
    end
    score = _candidate(work, problem, h, q)
  elseif q !== p
    score = _reuse_candidate(work, problem, draw, q)
  else
    # A different origin leaves epidemic and observation terms fixed.
    # An ancestor can change even with no change in any person's states.
    s = draw.score
    score = HistoryScore(s.epidemic, 0, s.observation, s.prior, 0)
    return (score=score, epidemic=0.0, observation=0.0)
  end
  score === nothing && return nothing
  delta = _epidemic_difference(work, m, old, p, draw.score.epidemic, h, q, score.epidemic)
  return (score=score, epidemic=delta,
          observation=_observation_change(problem, draw, h, q, score.observation))
end

function _joint_edit(work, problem, draw, state::EpidemicState)
  m, h, q, z = problem.model, state.history, state.parameters, state.transmissions
  (m isa EpidemicModel{ILM}) == (z === nothing) || return nothing
  change = _propose_edit(work, problem, draw, h, q)
  change === nothing && return nothing
  score = _joint_score(m, h, q, z, change.score, _genetic_cache(work, m, draw))
  isfinite(sum(score)) || return nothing
  ratio = _target_difference(problem, score, draw.score; epidemic=change.epidemic,
                             observation=change.observation)
  return HistoryDraw(state, score), ratio
end

_joint_edit(work, problem, draw, ::Nothing) = nothing
_joint_edit(work, problem, draw, edits::Tuple) =
  _joint_edit(work, problem, draw, _stage(draw.state, edits))
_joint_edit(work, problem, draw, h, links) = h === nothing ? nothing :
  _joint_edit(work, problem, draw, EpidemicState(h, links, draw.parameters))

function _rescore(work, problem, draw, h, links=draw.sources)
  result = _joint_edit(work, problem, draw, h, links)
  return result === nothing ? nothing : first(result)
end
