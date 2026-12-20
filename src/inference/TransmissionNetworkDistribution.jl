"""
    TransmissionNetworkDistribution(external, internal)
    TransmissionNetworkDistribution(networks)

Store a vector of external weights and a matrix of directed internal
weights indexed by source, then recipient. The shorter name is
`TNDistribution`. Supplying a nonempty vector of one-pass networks
instead gives the fraction of draws containing each link.

For a prior, `TNPrior` weights the possible origins of an acquisition.
Pathogen multiplies contributions by these weights and normalizes over
eligible origins. A zero weight excludes that origin. Positive weights
need not sum to one. If none can contribute, this acquisition has no
supported source.

A posterior table (`TNPosterior`) describes one link at a time.
For a question about a whole transmission chain, count it in individual
network draws. Keep [`Transmission`](@ref) links by episode for recurrence.
"""
struct TransmissionNetworkDistribution <: AbstractTN
  external::Array{Float64, 1}
  internal::Array{Float64, 2}

  function TransmissionNetworkDistribution(e::Vector{Float64},
                                           i::Array{Float64, 2})
    @boundscheck if !(length(e) == size(i, 1) == size(i, 2))
      error("Argument dimensions mismatched")
    end
    return new(e, i)
  end
end
function TransmissionNetworkDistribution(x::AbstractVector{TransmissionNetwork})
  # Accumulate only recorded edges; the posterior distribution itself may be dense.
  n = individuals(x[1])
  external, internal = zeros(n), zeros(n, n)
  for network in x
    individuals(network) == n || throw(DimensionMismatch("Network sizes differ"))
    external .+= network.external
    rows, cols, values = findnz(network.internal)
    for k in eachindex(values)
      internal[rows[k], cols[k]] += values[k]
    end
  end
  external ./= length(x)
  internal ./= length(x)
  return TransmissionNetworkDistribution(external, internal)
end

function TransmissionNetworkDistribution(x::Vector{TransmissionNetworkDistribution})
  return @inbounds TransmissionNetworkDistribution(mean([y.external for y in x]), mean([y.internal for y in x]))
end

"""Short name for [`TransmissionNetworkDistribution`](@ref)."""
const TNDistribution = TransmissionNetworkDistribution
"""An alias of [`TransmissionNetworkDistribution`](@ref) used for prior source weights."""
const TransmissionNetworkPrior = TransmissionNetworkDistribution
"""Short name for [`TransmissionNetworkPrior`](@ref)."""
const TNPrior = TransmissionNetworkPrior
"""An alias of [`TransmissionNetworkDistribution`](@ref) used for posterior link frequencies."""
const TransmissionNetworkPosterior = TransmissionNetworkDistribution
"""Short name for [`TransmissionNetworkPosterior`](@ref)."""
const TNPosterior = TransmissionNetworkPosterior

"""
    mode(tnd::TNDistribution)

For each recipient separately, select the origin with greatest positive
weight. Ties use the first origin, considering the external source first,
then roster order. Leave a column empty when all its weights are zero.

These are marginal choices. The combination can contain a cycle or
have zero joint probability. Use a sampled network when you need a
jointly supported set of links.
"""
function mode(tnd::TNDistribution)
  tn = TransmissionNetwork(individuals(tnd))
  for i = 1:individuals(tnd)
    txfreq = [tnd.external[i]; tnd.internal[:,i]]
    if any(txfreq .> 0.)
      source = findmax([tnd.external[i]; tnd.internal[:,i]])[2]
      if source == 1
        tn.external[i] = 1
      else
        tn.internal[source-1, i] = 1
      end
    end
  end
  return tn
end
