# Extra kernels for a fixed set of reports use the very same problem.
# Supply the finite proposal envelope implied by the hard date bounds.
function _course_problem(fit, mc)
  span, windows = _report_windows(fit, _stored_history(mc.current))
  evidence = Evidence(fit.evidence.data, fit.evidence.hidden, windows, fit.evidence.alignment)
  return _problem_with(fit.problem; model=_model_with(fit.model; window=span),
                       parameters=mc.current.parameters, evidence=evidence)
end

function _course_schedule(fit::MCMC{S,M}, mc, moves, target=GeneticTarget()) where {S,M}
  isempty(moves) && return nothing
  for move in moves
    move isa WithSources && M !== ILM &&
      throw(ArgumentError("WithSources needs a conventional ILM"))
    (move isa Union{LinkedShift,ReverseTransmission,SubtreeMove,ResampleSources,
                    JointIntroductions,ChangeSharedSource} ||
     move isa PairTimeMove && move.linked) && M === ILM &&
      throw(ArgumentError("This move needs retained links or WithSources"))
    inner = move isa WithSources ? move.move : move
    inner isa ClockShift && M !== PhyloILM &&
      throw(ArgumentError("ClockShift needs a PhyloILM with an estimated clock"))
    inner isa SIRTimeGibbs &&
      throw(ArgumentError("Use SIRTimeGibbs in place of the time standard deviation on a one-pass SIR fit"))
    inner isa Union{ResamplePath,ConditionalPath,UpdateParameters,RateScale,RateGibbs} &&
      throw(ArgumentError("Use extra_moves for dates and sources only. One-pass reports fix the case set."))
  end
  problem = _with_target(_course_problem(fit, mc), target)
  steps = map(enumerate(moves)) do item
    _prepare_move(mc, problem, last(item), first(item))
  end
  return (problem=problem, steps=steps, work=LikelihoodWorkspace(problem.model))
end

function _apply_course_moves(rng, mc::MarkovChain{S,M}, result, schedule) where {S,M}
  schedule === nothing && return result
  draw = first(result)
  problem = schedule.problem
  h = History(_stored_history(draw), problem.model.window)
  links = M === ILM ? nothing : _episode_links(h, _stored_links(draw))
  state = HistoryDraw(h, draw.parameters, links, draw.score)
  for step in schedule.steps
    previous = state.parameters
    state = _apply_step(rng, step, problem, state, schedule.work, 0)
    state.parameters === previous || step.move isa ClockShift ||
      throw(ArgumentError("Only ClockShift may update one-pass parameters in extra_moves"))
  end
  state.history === h && state.parameters === draw.parameters && state.sources == links && return result
  _same_marks(h, state.history) || throw(ArgumentError("One-pass moves must preserve the case set"))
  # Restore the conditional probabilities used by the next compact
  # transition. Retiming can change the weights even for fixed links.
  next, p = state.history, state.parameters
  events = Events{S}(next)
  net, terms = if M === ILM
    nothing, nothing
  else
    by_person = zeros(length(next.initial))
    logp = _source_score(problem.model, next, p, state.sources, by_person)
    isfinite(logp) || error("The resulting one-pass network has zero support")
    TransmissionNetwork(next, state.sources), by_person
  end
  return HistoryDraw(events, p, net, state.score), terms
end
