_subscript(i::Integer) = i<0 ? error("$i is negative") : join('₀'+d for d in reverse(digits(i)))

function _parameters(x::Union{RiskParameters,RiskPriors})
  groups = (x.sparks, x.susceptibility, x.infectivity, x.transmissibility, x.latency, x.removal)
  names = ("ϵ", "Ωs", "κ", "Ωt", "Ωl", "Ωr")
  return String[name * _subscript(i) for (name, group) in zip(names, groups)
                for i in 1:_group_length(group)]
end

function _parameters(x::N) where {N <: NucleicAcidSubstitutionModel}
  return ["$i" for i in propertynames(x)]
end

"""
Produces a data frame summarizing MCMC results.
"""
function Base.summary(
  mcmc::MCMC{S, M};
  burnin::Int64=0,
  thin::Int64=1,
  bychain::Bool=true,
  credibleinterval::Float64=0.95) where {
  S <: DiseaseStateSequence,
  M <: AbstractILM}

  !(0.0 <= credibleinterval <= 1.0) && error("`credibleinterval` must be between 0 and 1")
  ci = (1-credibleinterval)/2
  isempty(mcmc.markov_chains) && throw(ArgumentError("Start at least one chain before requesting a summary"))
  thin > 0 || throw(ArgumentError("thin must be positive"))
  burnin >= 0 || throw(ArgumentError("burnin must be nonnegative"))
  function trace(chain)
    burnin < length(chain.risk_parameters) || throw(ArgumentError("burnin must leave at least one sample in each chain"))
    indices = (burnin + 1):thin:length(chain.risk_parameters)
    values = convert(Matrix{Float64}, chain.risk_parameters[indices])
    if M == PhyloILM
      return hcat(values, convert(Matrix{Float64}, chain.substitution_model[indices]))
    end
    return values
  end
  params = _parameters(mcmc.markov_chains[1].risk_parameters[1])
  if M == PhyloILM
    append!(params, _parameters(mcmc.markov_chains[1].substitution_model[1]))
  end
  if bychain && length(mcmc.markov_chains) > 1
    df = DataFrame(parameter=String[],
                   chain=Int64[],
                   mean=Float64[],
                   var=Float64[],
                   CI=Tuple{Float64, Float64}[])
    for i = 1:length(mcmc.markov_chains)
      trace_array = trace(mcmc.markov_chains[i])
      append!(df,
        DataFrame(parameter = params,
                  chain = fill(i, size(trace_array, 2)),
                  mean = mean(trace_array, dims=1)[:],
                  var = var(trace_array, dims=1)[:],
                  CI = [Tuple(quantile(trace_array[:,j], [ci, 1-ci])) for j = 1:size(trace_array, 2)]))
    end
  else
    # Pool the retained rows once so every chain contributes to the summary.
    trace_array = reduce(vcat, map(trace, mcmc.markov_chains))
    df = DataFrame(parameter = params,
                   mean = mean(trace_array, dims=1)[:],
                   var = var(trace_array, dims=1)[:],
                   CI = [Tuple(quantile(trace_array[:,j], [ci, 1-ci])) for j = 1:size(trace_array, 2)])
  end
  return df
end
