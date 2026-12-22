# A block varies only the parents of the selected acquisitions. The list of
# children and the size check depend on the history and parameters, never
# on which of the possible parents the chain happens to have retained.
struct _SourceTable
  positions::Vector{Int}
  options::Vector{Vector{_SourceLog}}
  candidates::Union{Nothing,Vector{Tuple{Int,Int}}}
  # For sampled pairs logprob includes the proposal and multiplicity.
  logprob::Vector{Float64}
  genetic::Vector{Float64}
  peak::Float64
end

# Index a row of the Cartesian product without keeping a copy of every
# network. Change only the incoming links and preserve the supplied order.
function _assign_row!(links, positions, options, row, candidates)
  value = 0.
  k = row - 1
  for j in eachindex(positions)
    index = positions[j]
    if candidates === nothing
      k, digit = divrem(k, length(options[j]))
      option = 1+digit
    else
      option = candidates[row][j]
    end
    source, weight = options[j][option]
    links[index] = Transmission(links[index].child, source)
    value += weight
  end
  return value
end

# A table can be used by exact summation, a Gibbs draw, or an importance
# calculation on sampled candidates. Only sampled sets have an adjustment.
function _assignment_scores(model,h,p,links,positions,options,rows;
                            candidates=nothing, adjustment=nothing,
                            cache=nothing, allow_zero=false)
  # During MCMC preserve the accepted cache until we select a new state.
  # A standalone calculation can reuse the last valid tree instead.
  genetic = model isa EpidemicModel{PhyloILM}
  private = genetic && cache === nothing
  private && (cache = _GeneticCache())
  probs, scores = Vector{Float64}(undef,rows), zeros(rows)
  for row in 1:rows
    probs[row] = _assign_row!(links,positions,options,row,candidates)
    adjustment === nothing || (probs[row] += adjustment[row])
    if genetic
      scores[row] = _genetic_score(model,h,p,links,cache)
      _finish_genetic_proposal!(cache,private && isfinite(scores[row]))
    end
  end
  peak = maximum(scores)
  # No supported initial proposal means zero importance weight. This is
  # different from a missing pair, which uses the original assignment.
  isfinite(peak) || (allow_zero && peak == -Inf) ||
    throw(ArgumentError("Undefined sequence likelihood for a source assignment"))
  return _SourceTable(positions,options,candidates,probs,scores,peak)
end

# Subtract the same log likelihood from every row before scaling by
# power. A zero probability at a tied sample stays zero even at power zero.
function _row_logweight(t, power, row)
  score = t.genetic[row]
  return score == -Inf ? -Inf : t.logprob[row] + power*(score - t.peak)
end

function _source_logmass(t, power)
  value = -Inf
  for row in eachindex(t.logprob)
    value = _report_logadd(value, _row_logweight(t,power,row))
  end
  return value
end

# Integrate normalized hazards at the specified child episodes. The
# unconditional ILM is recovered only if the network prior leaves some
# supported origin for every acquisition. Genetic data couple origins.
function _parent_sum(m, h, p, links, group, limit, target)
  m isa EpidemicModel{ILM} && throw(ArgumentError("An ILM already integrates out all parents"))
  limit >= 1 || throw(ArgumentError("Use a positive maximum number of assignments"))
  selected = if group === :all
    nothing
  elseif group isa Union{Tuple,AbstractVector} && all(x -> x isa EpisodeID,group)
    keys = Set(EpisodeID(e.individual,e.id) for e in acquisitions(h))
    ids = Set(group)
    issubset(ids,keys) && length(ids) == length(group) && !isempty(ids) ||
      throw(ArgumentError("Select distinct acquisitions in this history"))
    ids
  else
    throw(ArgumentError("Use :all or a collection of child EpisodeIDs"))
  end
  include_child(child) = selected === nothing || child in selected
  retained = links === nothing ? Transmission[] : links
  genetic = m isa EpidemicModel{PhyloILM}
  z = genetic ? Transmission[l for l in retained if !include_child(l.child)] : Transmission[]
  positions, options = Int[], Vector{_SourceLog}[]
  rows = 1
  function integrate(child, origins)
    include_child(child) || return false
    if genetic
      rows <= div(limit,length(origins)) ||
        throw(ArgumentError("More than $limit assignments. Select fewer children or raise max_assignments."))
      rows *= length(origins)
      push!(z,Transmission(child,first(first(origins))))
      if length(origins) > 1
        push!(positions,length(z))
        push!(options,origins)
      end
    end
    return true
  end
  fixed = _source_score(m,h,p,retained; integrate=integrate)
  isfinite(fixed) && genetic || return fixed
  table = _assignment_scores(m,h,p,z,positions,options,rows; allow_zero=true)
  table.peak == -Inf && return -Inf
  return fixed + _source_logmass(table,target.power) + target.power * table.peak
end
