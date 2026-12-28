"""
    TransmissionNetworkPrior(external, internal)

Give each possible source a nonnegative weight. Use one external weight
per recipient. In the internal matrix, rows identify sources and columns
identify recipients. A zero weight rules out that source. The model
multiplies each eligible contribution by its weight, then normalizes
within the recipient's episode. The weights need not sum to one.

Use [`source_probabilities`](@ref) for a posterior answer by episode.
"""
struct TransmissionNetworkPrior <: AbstractTransmissionNetwork
  external::Vector{Float64}
  internal::Matrix{Float64}

  function TransmissionNetworkPrior(external::AbstractVector{<:Real}, internal::AbstractMatrix{<:Real})
    count = length(external)
    size(internal) == (count, count) ||
      throw(DimensionMismatch("Supply one row and one column for every recipient"))
    prior = new(Vector{Float64}(external), Matrix{Float64}(internal))
    _check_network_prior(prior, count)
    return prior
  end
end

"""
    link_frequencies(networks)

Count each directed link in equally weighted, one-episode network draws.
Return marginal frequencies as an external vector and an internal matrix
indexed by source, then recipient. Combining the most frequent links can
produce a cycle. Select one whole history to illustrate a possible outbreak.
For repeated episodes or weighted samples use [`transmission_probabilities`](@ref).
"""
function link_frequencies(networks::AbstractVector{<:TransmissionNetwork})
  isempty(networks) && throw(ArgumentError("Supply at least one recorded network"))
  count = individuals(first(networks))
  external = zeros(count)
  internal = zeros(count, count)
  for network in networks
    individuals(network) == count || throw(DimensionMismatch("Network sizes differ"))
    external .+= network.external
    sources, recipients, present = findnz(network.internal)
    for k in eachindex(present)
      internal[sources[k], recipients[k]] += present[k]
    end
  end
  return (external=external ./ length(networks), internal=internal ./ length(networks))
end
