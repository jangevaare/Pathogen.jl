module LinkCheck

using CSV, DataFrames, Statistics
import MCMCDiagnosticTools as D

# Retain one value per complete tree. A row represents a case, so
# filtering individual rows could combine incompatible sources.
function scores(rows, screened)
  truth = CSV.read(joinpath(@__DIR__, "validation.csv"), DataFrame; missingstring="NA")
  n = nrow(truth)
  @assert truth.id == 1:n && all(in(1:n), screened)
  local_ids = findall(.!ismissing.(truth.parent))
  external = in.(truth.id, Ref(screened))
  trees = sort(select(rows, :chain, :sweep, :id, :parent), [:chain, :sweep, :id])
  chains = sort(unique(trees.chain))
  sweeps = sort(unique(trees.sweep))
  @assert nrow(trees) == n*length(chains)*length(sweeps)
  cube(column) = reshape(column, n, length(sweeps), length(chains))
  @assert all(cube(trees.id) .== truth.id)
  @assert all(cube(trees.chain) .== reshape(chains, 1, 1, :))
  @assert all(cube(trees.sweep) .== reshape(sweeps, 1, :, 1))

  parents = cube(trees.parent)
  right = parents[local_ids,:,:] .== truth.parent[local_ids]
  same = (parents .== 0) .== external
  return (support=dropdims(mean(right; dims=1); dims=1),
          matches=dropdims(all(same; dims=1); dims=1))
end

# Matrices have one row per sweep and one column per chain. Keep this
# time order even when two consecutive saved trees fail the screen.
function compare(rows; screened=[6,19,23])
  x, keep = scores(rows, screened)
  lag = min(2500, size(x,1) ÷ 2 - 1)
  lag > 0 && size(x,2) >= 2 || error("Supply several draws from two or more chains")
  any(keep) || error("No complete trees matched these introductions")
  fraction = mean(keep)
  matched = all(keep) ? mean(x) : mean(x[keep])
  counts = vec(sum(keep; dims=1))
  represented = all(>(0), counts)
  represented || @warn "Some chains had no matching tree. Investigate before pooling." counts
  # The conditional mean is mean(keep*x) / mean(keep). Its first-order
  # fluctuations depend on the numerator and denominator together.
  residual = keep .* (x .- matched) ./ fraction
  difference = residual .- (x .- mean(x))
  mcse(v) = allequal(v) ? missing : D.mcse(v; kind=mean, maxlag=lag)
  agreement = D.ess_rhat(x; kind=:rank, maxlag=lag)
  return (; support=mean(x), mcse=mcse(x), rhat=agreement.rhat,
          bulk=agreement.ess, tail=D.ess(x; kind=:tail, maxlag=lag),
          matched_per_chain=counts, fraction,
          matched, matched_mcse=represented ? mcse(residual) : missing,
          change=matched-mean(x), change_mcse=represented ? mcse(difference) : missing)
end

end
