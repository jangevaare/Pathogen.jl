module PathogenMCMCDiagnosticToolsExt

using Statistics: mean, quantile
using Pathogen: DataFrame, MCMC, diagnostic_draws
import Pathogen: diagnostics
import MCMCDiagnosticTools

const OptionalEstimate = Union{Missing, Float64}
const Unavailable = (rhat=missing, ess_bulk=missing, ess_tail=missing, mcse_mean=missing)

function diagnostics(mcmc::MCMC; maxlag=nothing,
                     autocov_method=MCMCDiagnosticTools.AutocovMethod(), kwargs...)
  return diagnostics(diagnostic_draws(mcmc; kwargs...);
                     maxlag=maxlag, autocov_method=autocov_method)
end

_reported(value) = ismissing(value) || isnan(value) ? missing : value

function _estimates(draws, quantity, finite, lengths; maxlag, autocov_method)
  isempty(finite) && return (:all_missing, Unavailable)
  length(finite) == sum(lengths) || return (:partial_missing, Unavailable)
  all(==(first(finite)), finite) && return (:constant, Unavailable)
  all(==(first(lengths)), lengths) || return (:unequal_lengths, Unavailable)
  n = first(lengths)
  n >= 10 || return (:too_short, Unavailable)

  # Keep the original draw order in each column. The pooled descriptive
  # summaries use their own vector and do not rearrange these draws.
  samples = Matrix{Float64}(undef, n, length(lengths))
  for (column, chain) in enumerate(draws.values)
    @views samples[:, column] .= chain[:, quantity]
  end
  if all(column -> all(==(first(column)), column), eachcol(samples))
    # The chains are fixed at different values. A pooled mean is descriptive
    # only and a within-chain variance estimate cannot diagnose precision.
    return (:disagreeing_constants, Unavailable)
  end
  lag = maxlag === nothing ? n ÷ 2 - 1 : Int(min(n ÷ 2 - 1, maxlag))
  kwargs = (maxlag=lag, autocov_method=autocov_method)
  single = length(lengths) == 1
  if single
    bulk = MCMCDiagnosticTools.ess(samples; kind=:bulk, kwargs...)
    rhat = missing
  else
    rank = MCMCDiagnosticTools.ess_rhat(samples; kind=:rank, kwargs...)
    bulk, rhat = rank.ess, rank.rhat
  end
  tail = MCMCDiagnosticTools.ess(samples; kind=:tail, kwargs...)
  mcse = MCMCDiagnosticTools.mcse(samples; kind=mean, kwargs...)
  estimates = (rhat=_reported(rhat), ess_bulk=_reported(bulk),
               ess_tail=_reported(tail), mcse_mean=_reported(mcse))
  if autocov_method isa MCMCDiagnosticTools.FFTAutocovMethod &&
     any(ismissing, (estimates.ess_bulk, estimates.ess_tail, estimates.mcse_mean))
    # A split with no tail observations can have zero variance. The FFT
    # autocovariance divides by its zero-lag value. The direct estimator
    # gives this split its correct zero contribution without dropping it.
    return _estimates(draws, quantity, finite, lengths; maxlag=lag,
                      autocov_method=MCMCDiagnosticTools.AutocovMethod())
  end
  status = if single
    :single_chain
  elseif any(ismissing, estimates)
    :undefined
  else
    :estimated
  end
  return status, estimates
end

function _movement(draws, column, lengths, nfinite)
  (minimum(lengths) < 2 || nfinite != sum(lengths)) && return missing, missing
  frozen, transitions = 0, 0
  for chain in draws.values
    changes = count(i -> chain[i,column] != chain[i-1,column], 2:size(chain,1))
    frozen += iszero(changes)
    transitions += changes
  end
  return frozen, transitions / (nfinite - length(lengths))
end

function diagnostics(draws::NamedTuple; maxlag::Union{Nothing, Integer}=nothing,
                     autocov_method=MCMCDiagnosticTools.AutocovMethod())
  maxlag === nothing || maxlag > 0 || throw(ArgumentError("maxlag must be positive"))
  isempty(draws.chains) && throw(ArgumentError("Need at least one chain"))
  length(draws.names) == length(draws.roles) &&
    length(draws.chains) == length(draws.sweeps) == length(draws.values) &&
    all(i -> size(draws.values[i]) == (length(draws.sweeps[i]), length(draws.names)),
        eachindex(draws.values)) || throw(DimensionMismatch("Invalid diagnostic draw axes"))
  lengths = size.(draws.values, 1)
  table = DataFrame(quantity=String[], role=Symbol[], status=Symbol[], chains=Int[],
                    draws=Int[], finite_draws=Int[], mean=OptionalEstimate[],
                    q025=OptionalEstimate[], median=OptionalEstimate[], q975=OptionalEstimate[],
                    rhat=OptionalEstimate[], ess_bulk=OptionalEstimate[],
                    ess_tail=OptionalEstimate[], mcse_mean=OptionalEstimate[],
                    unchanged_chains=Union{Int,Missing}[], change_fraction=OptionalEstimate[])
  for (i, name) in enumerate(draws.names)
    finite = Float64[value for chain in draws.values for value in view(chain, :, i)
                     if value !== missing && isfinite(value)]
    status, estimates = _estimates(draws, i, finite, lengths;
                                   maxlag=maxlag, autocov_method=autocov_method)
    avg = isempty(finite) ? missing : mean(finite)
    limits = isempty(finite) ? (missing, missing, missing) : quantile(finite, [0.025, 0.5, 0.975])
    movement = _movement(draws, i, lengths, length(finite))
    push!(table, (name, draws.roles[i], status, length(lengths), sum(lengths), length(finite),
                  avg, limits..., estimates..., movement...))
  end
  return table
end

end
