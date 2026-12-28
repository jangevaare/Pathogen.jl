_free_covariance_indices(Σ) = [i for i in axes(Σ,1) if !iszero(Σ[i,i])]

function _gaussian_proposal(rng, center, Σ)
  n = length(center)
  size(Σ) == (n,n) || throw(DimensionMismatch("Proposal covariance and parameter counts must match"))
  n == 0 && return center
  all(i -> !iszero(Σ[i,i]),1:n) && return rand(rng,MvNormal(center,Σ))
  for i in 1:n
    if iszero(Σ[i,i]) && !(all(iszero,view(Σ,i,:)) && all(iszero,view(Σ,:,i)))
      throw(ArgumentError("A fixed parameter needs a zero covariance row and column"))
    end
  end
  free = _free_covariance_indices(Σ)
  isempty(free) && return center
  proposal = copy(center)
  proposal[free] = rand(rng,MvNormal(center[free],Σ[free,free]))
  return proposal
end
