"""
    ParameterTarget(logdensity, priors)

A fixed-dimensional conditional density in natural coordinates. Call
`target(x)` with a vector in the same order as `priors`. The log density
already includes the prior. Values outside the support have log density
`-Inf`. A target belongs to the current block only. Rebuild it when another
block changes the conditioning history, network or parameters.
"""
struct ParameterTarget{F,P}
  logdensity::F
  priors::P
end

Base.length(target::ParameterTarget) = length(target.priors)
function (target::ParameterTarget)(x)
  length(x) == length(target) || throw(DimensionMismatch("Wrong parameter count"))
  return target.logdensity(x)
end

abstract type AbstractParameterUpdate end

"""
    AdaptiveMH([covariance])

Random-walk Metropolis in natural coordinates. The optional starting
covariance defaults to the prior variances divided by ten times the
number of parameters. Set `adapt_cov=0` in `iterate!` for a fixed proposal.
"""
struct AdaptiveMH <: AbstractParameterUpdate
  covariance::Union{Nothing, Matrix{Float64}}
end
AdaptiveMH() = AdaptiveMH(nothing)

"""
    TransformedMH([covariance])

Random-walk Metropolis on unconstrained coordinates. One-sided supports
use log distance from the finite bound. Bounded intervals use scaled
logits. Adaptation uses these same coordinates. The default starting
standard deviation is 0.25 per coordinate. Samples and saved posterior
densities remain on the original scale.
"""
struct TransformedMH <: AbstractParameterUpdate
  covariance::Union{Nothing, Matrix{Float64}}
end
TransformedMH() = TransformedMH(nothing)

"""
    SliceUpdate([width=1.0]; max_steps=32)

Use random-permutation, stepping-out slice sampling in unconstrained
coordinates. Supply a positive width or one width per coordinate.
Load SliceSampling.jl on Julia 1.10 or newer to enable this update.
"""
struct SliceUpdate{W} <: AbstractParameterUpdate
  width::W
  max_steps::Int
  function SliceUpdate(width::W=1.0; max_steps::Integer=32) where W
    widths = width isa Real ? (width,) : width
    all(w -> isfinite(w) && w > 0, widths) || throw(ArgumentError("Widths must be finite and positive"))
    max_steps >= 1 || throw(ArgumentError("max_steps must be positive"))
    return new{W}(width, max_steps)
  end
end

# These are strictly interior maps. Never clip a proposal to a support
# endpoint, which would give that endpoint positive probability.
function _link(x, prior)
  a, b = minimum(prior), maximum(prior)
  a < x < b || throw(ArgumentError("A transformed update needs an interior starting value"))
  if isfinite(a)
    return isfinite(b) ? log(x - a) - log(b - x) : log(x - a)
  end
  return isfinite(b) ? log(b - x) : x
end

# Return x and log |dx/dz|. exp(-abs(z)) avoids overflow at either tail.
function _unlink(z, prior)
  a, b = minimum(prior), maximum(prior)
  if isfinite(a) && isfinite(b)
    u = exp(-abs(z))
    offset = (b - a) * (u / (1 + u))
    x = z < 0 ? a + offset : b - offset
    return x, log(b - a) - abs(z) - 2log1p(u)
  elseif isfinite(a)
    return a + exp(z), z
  elseif isfinite(b)
    return b - exp(z), z
  end
  return z, zero(z)
end

function _link_parameters(priors, x)
  length(x) == length(priors) || throw(DimensionMismatch("Wrong parameter count"))
  return [_link(x[i], priors[i]) for i in eachindex(x)]
end

function _unlink_parameters(priors, z)
  length(z) == length(priors) || throw(DimensionMismatch("Wrong parameter count"))
  x = similar(z)
  logjac = zero(eltype(z))
  for i in eachindex(z)
    x[i], correction = _unlink(z[i], priors[i])
    if !(minimum(priors[i]) < x[i] < maximum(priors[i])) || !isfinite(correction)
      return x, -Inf
    end
    logjac += correction
  end
  return x, logjac
end

struct _UnconstrainedTarget{T}
  target::T
end
Base.length(problem::_UnconstrainedTarget) = length(problem.target)
function (problem::_UnconstrainedTarget)(z)
  x, logjac = _unlink_parameters(problem.target.priors, z)
  return isfinite(logjac) ? problem.target(x) + logjac : -Inf
end

"""
    parameter_step(rng, update, target, current, state; covariance, iteration, adapt_until)

Perform one conditional parameter update. Define this method for an
`AbstractParameterUpdate` to add a sampler. `current` and the returned
`parameters` are natural-scale vectors. Treat `current` as read-only.
Return a named tuple with `parameters`, per-chain `state` (initially
`nothing`), and `accepted` (a Bool for Metropolis, otherwise `nothing`).
Optional `info` is a named tuple of sampler-specific diagnostics.

The callable `target` is new each sweep. Recompute values and gradients
at `current` before using a saved sampler state. Keep tuning information
between calls and stop adaptation at the cumulative `adapt_until`.
"""
function parameter_step end

function parameter_step(rng::AbstractRNG, update::Union{AdaptiveMH,TransformedMH},
                        target::ParameterTarget, current, state;
                        covariance, iteration, adapt_until)
  if update isa TransformedMH
    z = _link_parameters(target.priors, current)
    znew = rand(rng, MvNormal(z, covariance))
    _, oldjac = _unlink_parameters(target.priors, z)
    proposed, newjac = _unlink_parameters(target.priors, znew)
    correction = newjac - oldjac
  else
    proposed = rand(rng, MvNormal(current, covariance))
    correction = 0.0
  end
  old = target(current)
  isfinite(old) || throw(ArgumentError("Metropolis needs a finite current conditional log density"))
  new = isfinite(correction) ? target(proposed) : -Inf
  accepted = log(rand(rng)) <= new - old + correction && isfinite(new)
  return (parameters=accepted ? proposed : current, state=nothing, accepted=accepted,
          info=(support_failure=!isfinite(new),))
end

# Keep the sampler state separate from the moments. An update may use, for
# example, its own step-size adaptor and no empirical proposal covariance.
_initial_covariance(update::AbstractParameterUpdate, priors) = nothing
function _initial_covariance(update::AdaptiveMH, priors)
  update.covariance === nothing || return update.covariance
  d = length(priors)
  scales = Float64[var(priors[i]) / (10d) for i in 1:d]
  all(v -> isfinite(v) && v > 0.0, scales) ||
    throw(ArgumentError("Provide a proposal covariance when a prior lacks a finite positive variance"))
  return Matrix(Diagonal(scales))
end
function _initial_covariance(update::TransformedMH, priors)
  update.covariance === nothing || return update.covariance
  return Matrix(Diagonal(fill(0.25^2, length(priors))))
end
_adaptation_values(::AdaptiveMH, priors, x) = x
_adaptation_values(::TransformedMH, priors, x) = _link_parameters(priors, x)
