function Base.length(x::NASM)
  return length(fieldnames(typeof(x)))
end

function Base.getindex(x::NASM, i::Int64)
  return getproperty(x, fieldnames(typeof(x))[i])
end

# An unrestricted first argument conflicts with recipes for (data, times).
const _TraceIndices = Union{Integer, AbstractVector{<:Integer}, Colon}
_trace_indices(::Bool, values) = throw(ArgumentError("Use an integer index or a Boolean mask"))
_trace_indices(i::Integer, values) = i:i
_trace_indices(::Colon, values) = eachindex(values)
_trace_indices(indices::AbstractVector{<:Integer}, values) = indices
function _trace_indices(mask::AbstractVector{Bool}, values)
  checkbounds(values, mask)
  return findall(mask)
end

@recipe function f(iter::_TraceIndices,
                   x::AbstractVector{<:RiskParameters{T}}) where {T <: DiseaseStateSequence}
  xguide --> "Iteration"
  yguide --> "Value"
  legend --> :none
  seriestype := :path
  indices = _trace_indices(iter, x)
  indices, convert(Array{Float64, 2}, x[indices])
end

@recipe function f(iter::_TraceIndices, x::AbstractVector{T}) where {T <: NASM}
  xguide --> "Iteration"
  yguide --> "Value"
  legend --> :none
  seriestype := :path
  indices = _trace_indices(iter, x)
  indices, convert(Array{Float64, 2}, x[indices])
end

@recipe function f(iter::_TraceIndices, p::Int64, x::MCMC{S, M}) where {S <: DiseaseStateSequence, M <: AbstractILM}
  np = length(x.markov_chains[1].risk_parameters[1])
  sp = 0
  if M == PhyloILM
    sp += length(x.markov_chains[1].substitution_model[1])
  end
  xguide --> "Iteration"
  yguide --> "Value"
  guidefontsize --> 8
  seriestype --> :path
  if 1 <= p <= np
    for i in eachindex(x.markov_chains)
      @series begin
        label --> "Markov chain $i"
        seriescolor --> _style(i).color
        linestyle --> _style(i).line
        values = x.markov_chains[i].risk_parameters
        indices = _trace_indices(iter, values)
        indices, getindex.(values[indices], p)
      end
    end
  elseif np < p <= (np + sp)
    for i in eachindex(x.markov_chains)
      @series begin
        label --> "Markov chain $i"
        seriescolor --> _style(i).color
        linestyle --> _style(i).line
        values = x.markov_chains[i].substitution_model
        indices = _trace_indices(iter, values)
        indices, getindex.(values[indices], p-np)
      end
    end
  else
    error("Invalid parameter index")
  end
end

@recipe function f(iter::_TraceIndices, x::MCMC{S, M}) where {S <: DiseaseStateSequence, M <: AbstractILM}
  np = length(x.markov_chains[1].risk_parameters[1])
  if M == PhyloILM
    np += length(x.markov_chains[1].substitution_model[1])
  end
  layout --> (np, 1)
  legend --> :none
  link --> :y
  for i = 1:np
    @series begin
      subplot := i
      iter, i, x
    end
  end
end

# Use the completed sweep on the horizontal axis. Sampling may have
# continued without saving all the intermediate histories.
function _parameter_traces(fit, name, burnin, thin)
  retained = _retained(fit, burnin, thin)
  names = _draw_names(fit, first(fit.markov_chains).current.parameters)
  index = findfirst(==(name), names)
  index === nothing && throw(ArgumentError("Choose an estimated parameter from $names"))
  traces = [(Int[], Float64[]) for _ in fit.markov_chains]
  for (c, sweep, draw) in retained
    x, y = traces[c]
    push!(x, sweep)
    push!(y, _draw_values(fit, draw.parameters)[index])
  end
  return traces
end

@recipe function f(name::Symbol, fit::MCMC; burnin=1, thin=1)
  xguide --> "Completed sweep"
  yguide --> string(name)
  legend --> :outerright
  for (i, points) in enumerate(_parameter_traces(fit, name, burnin, thin))
    @series begin
      label --> "Chain $i"
      seriescolor --> _style(i).color
      linestyle --> _style(i).line
      seriestype := :path
      points
    end
  end
end
