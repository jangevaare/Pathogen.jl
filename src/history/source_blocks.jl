# A block varies only the parents of the selected acquisitions. The list of
# children and the size check depend on the history and parameters, never
# on which of the possible parents the chain happens to have retained.
struct _SourceTable
  positions::Vector{Int}
  options::Vector{Vector{_SourceLog}}
  logprob::Vector{Float64}
  genetic::Vector{Float64}
  peak::Float64
end

function _check_source_indices(move,n)
  all(key -> first(key) <= n,move.children) || throw(ArgumentError("Child index outside the roster"))
end

function _source_block_indices(move, h)
  _check_source_indices(move,individuals(h))
  children = Set{Int}()
  for (i,k) in move.children
    e = _acquired_event(h,i,k)
    e === nothing && return nothing
    push!(children,e.id)
  end
  return children
end

# Index a row of the Cartesian product without keeping a copy of every
# network. Change only the incoming links and preserve the supplied order.
function _assign_row!(links, positions, options, row)
  value = 0.
  k = row - 1
  for j in eachindex(positions)
    index = positions[j]
    k, option = divrem(k, length(options[j]))
    source, weight = options[j][1+option]
    links[index] = Transmission(links[index].child, source)
    value += weight
  end
  return value
end

function _source_choices(move::ResampleSources, model, draw)
  h, p = draw.history, draw.parameters
  selected = _source_block_indices(move,h)
  selected === nothing && return nothing
  positions, options = Int[], Vector{_SourceLog}[]
  links = draw.sources
  rows = 1
  ok = _each_source(model,h,p; ids=isempty(selected) ? nothing : selected) do child, logs
    length(logs) == 1 && return true
    rows <= div(move.max_assignments, length(logs)) || return false
    rows *= length(logs)
    push!(positions, findfirst(t -> t.child == child, links))
    push!(options,logs)
    return true
  end
  ok && rows > 1 || return nothing
  return (positions=positions, options=options, rows=rows)
end

function _source_table(move::ResampleSources, model, draw, cache=nothing)
  choices = _source_choices(move,model,draw)
  choices === nothing && return nothing
  positions, options, rows = choices.positions, choices.options, choices.rows
  h, p, links = draw.history, draw.parameters, copy(draw.sources)
  # During MCMC preserve the accepted cache until we select a new state.
  # A standalone calculation can reuse the last valid tree instead.
  genetic = model isa EpidemicModel{PhyloILM}
  private = genetic && cache === nothing
  private && (cache = _GeneticCache())
  probs, scores = Vector{Float64}(undef,rows), zeros(rows)
  for row in 1:rows
    probs[row] = _assign_row!(links,positions,options,row)
    if genetic
      scores[row] = _genetic_score(model,h,p,links,cache)
      _finish_genetic_proposal!(cache,private && isfinite(scores[row]))
    end
  end
  peak = maximum(scores)
  peak == -Inf && return nothing
  isfinite(peak) || throw(ArgumentError("Undefined sequence likelihood for a source assignment"))
  return _SourceTable(positions,options,probs,scores,peak)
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

function _assignment(t, row, draw, model, cache=nothing)
  previous = draw.sources
  links = copy(previous)
  _assign_row!(links,t.positions,t.options,row)
  links == previous && return draw
  h, p, s = draw.history, draw.parameters, draw.score
  # Only a selected row can install a new accepted forest.
  genetic = cache === nothing ? t.genetic[row] : _genetic_score(model,h,p,links,cache)
  source = _source_score(model,h,p,links)
  score = HistoryScore(s.epidemic,source,s.observation,s.prior,genetic)
  history = getfield(draw,:history)
  z = history isa Events ? TransmissionNetwork(h,links) : links
  return HistoryDraw(history,p,z,score)
end

function _draw_assignment(rng, t, draw, model, power, cache=nothing)
  mass = _source_logmass(t,power)
  choices = [i => (_row_logweight(t,power,i)-mass) for i in eachindex(t.logprob)]
  row = first(_draw_origin(rng,choices))
  return _assignment(t,row,draw,model,cache)
end
