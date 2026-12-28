"""
    GeneticTarget(power=1.0)

Give the sequence log likelihood a weight between zero and one. All
other contributions keep their full weight. The default gives the usual
posterior. Every weight, including zero, requires a supported, finite
sequence score. This keeps hard sample dates, ancestry constraints and
impossible sequence patterns out of the auxiliary distributions.

A target changes how a transition uses the score. Stored draws and
a component audit always contain the original, unweighted contributions.
"""
struct GeneticTarget
  power::Float64
  function GeneticTarget(power::Real=1.0)
    0 <= power <= 1 || throw(ArgumentError("Use a genetic likelihood power between zero and one"))
    return new(Float64(power))
  end
end

# A common support at zero avoids treating a failed genealogy as zero
# evidence or multiplying a negative infinity by zero.
_sequence_term(target::GeneticTarget, score) = isfinite(score) ? target.power * score : -Inf

"""
    logtarget(draw.components)
    logtarget(target::GeneticTarget, draw.components)
    logtarget(problem, draw.components)

Reuse the saved log contributions to calculate the log posterior up to
a constant. The first form gives all evidence its full weight. A custom
move extending [`apply_move`](@ref) can pass its inference problem to
respect the current genetic weight. Proposal probabilities belong in
the transition. To evaluate a proposed history afresh, pass the state
to `logtarget(problem, state)`.
"""
logtarget(score::HistoryScore) = logtarget(GeneticTarget(), score)
function logtarget(target::GeneticTarget, score::HistoryScore)
  for name in fieldnames(HistoryScore)
    term = getfield(score, name)
    isfinite(term) || term == -Inf || throw(DomainError(term, "Undefined log contribution for $name"))
  end
  target.power == 1 && return sum(score)
  return score.epidemic + score.observation + score.prior +
         _sequence_term(target,score.genetic) + score.source
end

function _genetic_difference(problem, next, old)
  return _sequence_term(problem.target, next - old)
end

# Local edits may have an accurate difference even when rounding an
# enormous full score loses the entire change. Accept those differences
# explicitly. The assignment term only cancels for a matching proposal.
function _target_difference(problem, change, old; include_prior=true, include_sources=true)
  next = change.score
  ratio = change.epidemic + change.observation
  include_prior && (ratio += next.prior - old.prior)
  include_sources && (ratio += next.source - old.source)
  return ratio + _genetic_difference(problem,next.genetic,old.genetic)
end
