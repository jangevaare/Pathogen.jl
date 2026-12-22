function _selected_block(block; sampling=false)
  block === nothing || (block isa ResampleSources && block.children !== nothing) ||
    throw(ArgumentError("Choose a named acquisition, a group or :all in source_block=ResampleSources(...)"))
  if block !== nothing
    iszero(block.proposals) || (sampling && length(block.children) == 2) ||
      throw(ArgumentError("Only a pair in annealed_smc can use source proposals. For an exact sum use proposals=0."))
  end
  return block
end

function _check_source_block(block, fit; sampling=false)
  _selected_block(block; sampling=sampling)
  block === nothing || _check_source_indices(block,length(_roster(fit)))
end

function _path_source_block(m, block)
  block === nothing && return nothing
  m isa EpidemicModel{PhyloILM} ||
    throw(ArgumentError("A path update already sums over all origins without sequence data"))
  _check_source_indices(block,length(m.initial))
  return block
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

function _source_choices(move::ResampleSources, model, draw)
  h, p = draw.history, draw.parameters
  selected = _source_block_indices(move,h)
  selected === nothing && return nothing
  positions, options = Int[], Vector{_SourceLog}[]
  links = draw.sources
  rows = 1
  ok = _each_source(model,h,p; ids=isempty(selected) ? nothing : selected) do child, logs
    length(logs) == 1 && iszero(move.proposals) && return true
    # A pair proposal still needs an origin with a single possible
    # value. Above the budget we only need to know the table is large.
    if rows !== nothing
      if rows <= div(move.max_assignments,length(logs))
        rows *= length(logs)
      elseif move.proposals > 0
        rows = nothing
      else
        return false
      end
    end
    push!(positions, findfirst(t -> t.child == child, links))
    push!(options,logs)
    return true
  end
  ok && rows != 1 || return nothing
  return (positions=positions, options=options, rows=rows)
end

# A proposed pair can come from either part of this mixture. Evaluate
# the probability of the pair, including both routes to a common parent.
# Use stable episode identities, even if a person has been infected twice.
function _pair_proposal(options)
  independent = [[k => _mixed_origin(last(x[k]),length(x),0.5)
                  for k in eachindex(x)] for x in options]
  right = Dict(first(x) => k for (k,x) in enumerate(options[2]))
  shared = Tuple{Int,Int}[]
  for (i,(source,_)) in enumerate(options[1])
    source === nothing && continue
    j = get(right, source, 0)
    j > 0 && push!(shared, (i,j))
  end
  return (independent=independent, shared=shared)
end

function _propose_pair(rng, q)
  if !isempty(q.shared) && rand(rng) < 0.5
    return rand(rng, q.shared)
  end
  i = first(_draw_origin(rng,q.independent[1]))
  j = first(_draw_origin(rng,q.independent[2]))
  return (i,j)
end

function _pair_logq(q, options, pair)
  i, j = pair
  value = last(q.independent[1][i]) + last(q.independent[2][j])
  isempty(q.shared) && return value
  a, b = first(options[1][i]), first(options[2][j])
  a !== nothing && a == b && return _mixed_origin(value,length(q.shared),0.5)
  return value - log(2.)
end

# Conditional on the selected slot, all other slots have law q. An
# initial particle has no selected slot and needs n independent draws.
# Score duplicate pairs once but keep their multiplicities in the sum.
function _pair_pool(rng, options, links, positions, n, initial)
  q = _pair_proposal(options)
  rows, counts = Tuple{Int,Int}[], Int[]
  seen = Dict{Tuple{Int,Int},Int}()
  for i in 1:n
    pair = if i == 1 && !initial
      ntuple(j -> findfirst(x -> first(x) == links[positions[j]].source,options[j]),2)
    else
      _propose_pair(rng,q)
    end
    k = get!(seen,pair,length(rows)+1)
    if k > length(rows)
      push!(rows,pair)
      push!(counts,0)
    end
    counts[k] += 1
  end
  adjustment = [log(counts[k]/n) - _pair_logq(q,options,rows[k]) for k in eachindex(rows)]
  return rows, adjustment
end

# Given dates and rates a TNILM has independent parents. Draw both
# directly, even when a pair would need a large table with sequences.
function _draw_pair_directly(rng,move,model,draw,work)
  choices = _source_choices(move,model,draw)
  choices === nothing && return _infeasible(work, draw)
  links = copy(draw.sources)
  for (k,logs) in zip(choices.positions,choices.options)
    links[k] = Transmission(links[k].child,first(_draw_origin(rng,logs)))
  end
  h, p, s = draw.history, draw.parameters, draw.score
  score = HistoryScore(s.epidemic,_source_score(model,h,p,links),s.observation,s.prior,s.genetic)
  return _accepted(work, HistoryDraw(h,p,links,score))
end

function _source_table(move::ResampleSources, model, draw, cache=nothing;
                       rng=nothing, initial=false)
  choices = _source_choices(move,model,draw)
  choices === nothing && return nothing
  positions, options, rows = choices.positions, choices.options, choices.rows
  h, p, links = draw.history, draw.parameters, copy(draw.sources)
  candidates = adjustment = nothing
  if rows === nothing
    rng === nothing && throw(ArgumentError("A sampled pair needs a random stream"))
    candidates, adjustment = _pair_pool(rng,options,links,positions,move.max_assignments,initial)
    rows = length(candidates)
  end
  return _assignment_scores(model,h,p,links,positions,options,rows;
                            candidates=candidates,adjustment=adjustment,
                            cache=cache,allow_zero=initial)
end

function _assignment(t, row, draw, model, cache=nothing)
  previous = draw.sources
  links = copy(previous)
  _assign_row!(links,t.positions,t.options,row,t.candidates)
  links == previous && return draw
  h, p, s = draw.history, draw.parameters, draw.score
  # Only a selected row can install a new accepted forest.
  genetic = cache === nothing ? t.genetic[row] : _genetic_score(model,h,p,links,cache)
  source = _source_score(model,h,p,links)
  score = HistoryScore(s.epidemic,source,s.observation,s.prior,genetic)
  history = _stored_history(draw)
  z = history isa Events ? TransmissionNetwork(h,links) : links
  return HistoryDraw(history,p,z,score)
end

function _draw_assignment(rng, t, draw, model, power, cache=nothing)
  mass = _source_logmass(t,power)
  choices = [i => (_row_logweight(t,power,i)-mass) for i in eachindex(t.logprob)]
  row = first(_draw_origin(rng,choices))
  return _assignment(t,row,draw,model,cache)
end
