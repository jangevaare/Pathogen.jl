function _outdegree(x::TN) where {TN <: Union{TNDistribution, TransmissionNetwork}}
  infected = [x.external[i] > 0 || any(x.internal[:, i] .> 0) for i = 1:individuals(x)]
  return sum(x.internal[infected, infected], dims=2)
end

@recipe function plot(x::TN) where {TN <: Union{TNDistribution, TransmissionNetwork}}
  seriestype := :histogram
  legend --> :none
  xguide --> "Out degree"
  yguide --> "Frequency"
  od = vec(_outdegree(x))
  largest = isempty(od) ? 0 : ceil(Int, maximum(od))
  # Centre each bin on an integer, including zero for graphs with no edges.
  bins --> (-0.5:1.0:(largest + 0.5))
  od
end
