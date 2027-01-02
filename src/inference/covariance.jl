# A chain needs only these running moments, even if we keep no warmup draws.
# The lower triangle is authoritative. Mirroring it on read avoids round-off
# differences between the two copies of the same cross-product.
mutable struct RunningCovariance
  n::Int
  mean::Vector{Float64}
  scatter::Matrix{Float64}
  difference::Vector{Float64}
  last_failure::Union{Nothing,String}
end

RunningCovariance(dimension::Integer=0) =
  RunningCovariance(0, zeros(dimension), zeros(dimension, dimension), zeros(dimension), nothing)

# Welford's centred update, in its multivariate form. Subtract the OLD mean
# on the left and the NEW mean on the right. Rejections count as repeated
# observations of the same point, just as they do in a saved chain.
function _record_parameters!(moments::RunningCovariance, values)
  if moments.n == 0 && isempty(moments.mean)
    dimension = length(values)
    moments.mean = zeros(dimension)
    moments.scatter = zeros(dimension, dimension)
    moments.difference = zeros(dimension)
  end
  length(values) == length(moments.mean) ||
    throw(DimensionMismatch("The proposal block changed size during warmup"))
  all(isfinite, values) || throw(ArgumentError("Warmup parameters must be finite"))
  moments.n += 1
  for i in eachindex(values)
    moments.difference[i] = values[i] - moments.mean[i]
    moments.mean[i] += moments.difference[i] / moments.n
  end
  for j in eachindex(values)
    centred = values[j] - moments.mean[j]
    for i in j:length(values)
      moments.scatter[i,j] += moments.difference[i] * centred
    end
  end
  return moments
end

function _sample_covariance(moments::RunningCovariance)
  moments.n >= 2 || throw(ArgumentError("At least two sweeps are needed for sample covariance"))
  return Matrix(Symmetric(moments.scatter, :L)) ./ (moments.n - 1)
end

# The regularizer has the units and relative scales of the original
# proposal. In particular it can restore full rank when two coordinates
# have always moved together, or the first several proposals were rejected.
function _adapted_covariance(moments::RunningCovariance, initial, previous, regularization)
  moments.n < 2 && return initial
  free = [i for i in axes(initial,1) if !iszero(initial[i,i])]
  isempty(free) && return initial
  empirical = _sample_covariance(moments)
  proposal = (2.38^2 / length(free)) .* empirical[free,free] .+
             regularization .* initial[free,free]
  failure = if !all(isfinite, proposal)
    "The estimated covariance contains a nonfinite value."
  elseif !issymmetric(proposal)
    "The estimated covariance is asymmetric."
  elseif !isposdef(proposal)
    "The estimated covariance is not positive definite after regularization."
  end
  if failure !== nothing
    moments.last_failure = failure
    return something(previous, initial)
  end
  length(free) == size(initial,1) && return proposal
  covariance = zeros(size(initial))
  covariance[free,free] = proposal
  return covariance
end
