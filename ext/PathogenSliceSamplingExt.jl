module PathogenSliceSamplingExt

import AbstractMCMC, SliceSampling
using Random: AbstractRNG
using Pathogen: ParameterTarget, SliceUpdate, _UnconstrainedTarget, _link_parameters, _unlink_parameters
import Pathogen: parameter_step

# The package counts successful expansions together with shrinkage proposals.
# Keep those counts separate and also count the unsuccessful endpoint probes.
struct _CountExpansions{A,W} <: SliceSampling.AbstractUnivariateSliceSampling
  algorithm::A
  window::W
  max_proposals::Int
  expansions::Base.RefValue{Int}
end

function SliceSampling.find_interval(rng, axis::_CountExpansions, model, w, level, start)
  l, r, n = SliceSampling.find_interval(rng, axis.algorithm, model, w, level, start)
  axis.expansions[] += n
  return l, r, n
end

function parameter_step(rng::AbstractRNG, update::SliceUpdate, target::ParameterTarget,
                        current, state; covariance, iteration, adapt_until)
  width = update.width
  if !(width isa Real) && length(width) != length(current)
    throw(DimensionMismatch("Provide one slice width per parameter"))
  end
  expansions, calls = Ref(0), Ref(0)
  function axis(w)
    alg = SliceSampling.SliceSteppingOut(w; max_stepping_out=update.max_steps)
    return _CountExpansions(alg, alg.window, alg.max_proposals, expansions)
  end
  algorithm = SliceSampling.RandPermGibbs(width isa Real ? axis(width) : [axis(w) for w in width])
  function counted(x)
    calls[] += 1
    return target(x)
  end
  model = AbstractMCMC.LogDensityModel(_UnconstrainedTarget(ParameterTarget(counted, target.priors)))
  z = _link_parameters(target.priors, current)
  # The package's first step initializes a Gibbs state with the current
  # conditional score. The second performs one random-order coordinate sweep.
  point, initial = AbstractMCMC.step(rng, model, algorithm; initial_params=z)
  isfinite(point.lp) || throw(ArgumentError("Slice sampling needs a finite current conditional log density"))
  transition, _ = AbstractMCMC.step(rng, model, algorithm, initial)
  x, logjac = _unlink_parameters(target.priors, transition.params)
  isfinite(logjac) || error("Slice sampling left the support of the target")
  return (parameters=x, state=nothing, accepted=nothing,
          info=(slice_proposals=sum(transition.info.num_proposals),
                slice_expansions=expansions[], target_calls=calls[]))
end

end
