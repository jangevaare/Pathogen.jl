# A collapsed update in a joint chain must restore the current conditional
# before another transition, diagnostic or saved draw can see the result.
function _restore_sources(rng, m::EpidemicModel{TNILM}, h, p, score)
  links, term = _draw_sources(rng, m, h, p)
  return HistoryDraw(h, p, links, _with_source(score, term))
end
function _restore_sources(rng, m::EpidemicModel{ILM}, h, p, score)
  return HistoryDraw(h, p, nothing, _with_source(score, 0.0))
end

# In a marginal update, the conditional distribution of TN links is
# restored on *both* branches. Genetic evidence prohibits this redraw.
function _after_collapse(rng, m, draw)
  return m isa EpidemicModel{TNILM} ?
    _restore_sources(rng, m, draw.history, draw.parameters, draw.score) : draw
end

# A sequence can change the relative probabilities of whole networks.
# Use this draw to initialize a chain, or as a proposal with the missing
# likelihood in the MH ratio. Never use it to complete a collapsed step.
function _propose_sources(rng, m::EpidemicModel{PhyloILM}, h, p, score, genetics=nothing)
  links, term = _draw_sources(rng, m, h, p)
  joint = HistoryScore(score.epidemic, term, score.observation, score.prior,
                       _genetic_score(m, h, p, links, genetics))
  return HistoryDraw(h, p, links, joint)
end

# Conditional on the other parents, integrate the selected origins at
# this history. If an episode is absent or the table would be too large,
# integrate none. This rule depends only on the history and parameters.
function _path_evidence(block, model, draw, power, cache)
  table = _source_table(block, model, draw, cache; initial=true)
  table === nothing && return (table=nothing, peak=draw.score.genetic, relative=0.0)
  return (table=table, peak=table.peak, relative=_source_logmass(table,power))
end

# Parents outside the block are proposed from their normalized epidemic
# weights. Those weights cancel in both directions, even when the two
# histories use different blocks. The remaining evidence is the sum of
# parent probabilities times powered sequence likelihoods. A rejected
# path still needs a conditional draw at the old history.
function _integrated_path(rng, work, problem, draw, candidate, ratio, block)
  m, power = problem.model, problem.target.power
  cache = _genetic_cache(work, m, draw)
  previous = _path_evidence(block, m, draw, power, cache)
  state, table, decision = draw, previous.table, :infeasible
  if candidate !== nothing
    next = _path_evidence(block, m, candidate, power, cache)
    if isfinite(next.peak)
      ratio += power * (next.peak - previous.peak) + (next.relative - previous.relative)
      if log(rand(rng)) < ratio
        state, table, decision = candidate, next.table, :accepted
      else
        decision = :rejected
      end
    end
  end
  if table !== nothing
    state = _draw_assignment(rng, table, state, m, power)
  end
  # Enumerating rows discarded the proposed forest. Stage exactly the
  # selected state, including a new parent after a rejected path.
  if state !== draw
    _genetic_score(m, state.history, state.parameters, state.sources, cache)
  end
  return _outcome(work, state, decision; commit=state !== draw)
end

function apply_move(rng, move::ResampleSources, problem, draw, work)
  draw.sources === nothing && throw(ArgumentError("ResampleSources requires TNILM or PhyloILM"))
  m = problem.model
  if move.children === nothing
    m isa EpidemicModel{TNILM} && return _accepted(work, _after_collapse(rng, m, draw))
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
  _require_sources(m)
  joint = _build_model(TNILM, m.graph, m.population, m.initial, m.window, m.rates, m.changes,
                       nothing, m.conditioning, nothing, m.observations)
  spec = _problem_with(problem; model=joint)
  state = _restore_sources(rng, joint, draw.history, draw.parameters, draw.score)
  result = apply_move(rng, step.move, spec, state, work)
  return _restore_sources(rng, m, result.history, result.parameters, result.score)
end
