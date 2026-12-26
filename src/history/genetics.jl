"""
    SequenceSample(id, individual, time[, sequence])

A sample with a stable positive ID, roster index and collection date.
Omit the sequence for simulation. For inference, supply aligned `DNASeq`
or `RNASeq` observations. A sample belongs to the episode in progress
immediately after any jumps at its collection date.
"""
struct SequenceSample
  id::Int
  individual::Int
  time::Float64
  sequence::Union{Nothing,DNASeq,RNASeq}

  function SequenceSample(id::Integer, individual::Integer, time::Real,
                          sequence::Union{Nothing,DNASeq,RNASeq}=nothing)
    id > 0 && individual > 0 || throw(ArgumentError("Sample and individual IDs must be positive"))
    date = Float64(time)
    (isfinite(date) || date == -Inf) || throw(ArgumentError("Missing date for sample $id"))
    return new(id, individual, date, sequence)
  end
end

function _ordered_samples(samples)
  rows = collect(SequenceSample, samples)
  allunique([s.id for s in rows]) || throw(ArgumentError("Duplicate sample ID"))
  return sort!(rows, by=s -> (s.time, s.id))
end

function _alignment(rows, ::Type{T}) where T
  sequences = Dict{Int,T}()
  for s in rows
    s.sequence isa T || throw(ArgumentError("Use a single sequence type for all samples"))
    length(s.sequence) == length(first(rows).sequence) ||
      throw(DimensionMismatch("Sequences must have the same number of sites"))
    sequences[s.id] = s.sequence
  end
  return sequences
end

# Each observed sequence has a stable identity and a collection date.
# Build one index when binding the measurements. No chain owns a copy.
struct _Alignment{T}
  samples::Vector{SequenceSample}
  sequences::Dict{Int,T}
end

function _Alignment(samples)
  rows = _ordered_samples(samples)
  isempty(rows) && throw(ArgumentError("A genetic fit needs at least one sequence"))
  any(s -> s.sequence === nothing, rows) &&
    throw(ArgumentError("Pass sampling dates without sequences to observe"))
  return _Alignment(rows, _alignment(rows, typeof(first(rows).sequence)))
end

"""
    GeneticData(substitution[, samples]; root=:independent)

Specify the substitution model, either a fixed value such as `JC69(0.1)`
or a function of the parameters, e.g. `p -> JC69(p.λ)`. The root specifies
how introductions are related. By default each entry episode and external
introduction starts an independent stationary lineage. A finite root date
at or before the start of follow-up specifies a shared ancestor. Only the
four one-pass presets allow `:legacy`. It restores the old clock origin
and the use of report dates, including reports after removal.

Keep the model reusable by supplying dated [`SequenceSample`](@ref)s to
`MCMC(model; samples=records)`. The shorter `GeneticData(substitution,
samples)` form binds those measurements in advance. Both forms use the
same data in the likelihood. Omit samples for a simulation.

The likelihood sums over ancestral bases by pruning each tree from
tips to root. See Felsenstein on [discrete characters (1973)](https://doi.org/10.1093/sysbio/22.3.240)
and [DNA sequences (1981)](https://doi.org/10.1007/BF01734359).
"""
struct GeneticData{M,A}
  substitution::M
  root::Union{Float64,Symbol}
  alignment::A

  function GeneticData(substitution, samples=(); root=:independent)
    if root isa Real
      root = Float64(root)
      isfinite(root) || throw(ArgumentError("Specify a finite root date"))
    elseif !(root in (:independent, :legacy))
      throw(ArgumentError("Use :independent, :legacy or a shared root date"))
    end
    data = isempty(samples) ? nothing : _Alignment(samples)
    return new{typeof(substitution),typeof(data)}(substitution, root, data)
  end

  function GeneticData(g::GeneticData{M}, data::Union{Nothing,_Alignment}) where M
    return new{M,typeof(data)}(g.substitution, g.root, data)
  end
end

function Base.getproperty(g::GeneticData, name::Symbol)
  name === :samples && return g.alignment === nothing ? SequenceSample[] : g.alignment.samples
  name === :sequences && return g.alignment === nothing ? Dict{Int,Nothing}() : g.alignment.sequences
  return getfield(g,name)
end
Base.propertynames(::GeneticData,private::Bool=false) =
  (:substitution,:root,:samples,:sequences,:alignment)

# A bound view is just an immutable model with a reference to the fixed
# records. Priors and observations are never copied into a chain state.
function _with_alignment(m, alignment)
  m.genetics === nothing && return m
  g = m.genetics
  return g.alignment === alignment ? m : _model_with(m; genetics=GeneticData(g,alignment))
end

function _bind_samples(m, samples)
  samples === nothing && return m
  m isa EpidemicModel{PhyloILM} || throw(ArgumentError("Only PhyloILM accepts sequence observations"))
  m.genetics.alignment === nothing ||
    throw(ArgumentError("Supply samples once, in GeneticData or alongside the model"))
  data = _Alignment(samples)
  _validate_samples(data.samples,m.genetics.root,m.graph,length(m.initial),m.window)
  return _with_alignment(m,data)
end

function _validate_samples(samples, root, graph, n, span)
  # A one-pass report always identifies its episode, even after removal.
  # Applying this rule to recurrent infections could silently attach a
  # sample collected between episodes to the previous infection.
  root === :legacy && !_one_pass_preset(graph) &&
    throw(ArgumentError("Legacy report dates require SI, SIR, SEI or SEIR. Use :independent or a shared root date."))
  root isa Real && root > span[1] &&
    throw(ArgumentError("The shared ancestor must precede or coincide with process entry"))
  for s in samples
    s.individual <= n || throw(ArgumentError("Unknown individual for sample $(s.id)"))
    root === :legacy || span[1] <= s.time <= span[2] ||
      throw(ArgumentError("Sample $(s.id) outside follow-up"))
  end
end

function _validate_genetics(g, graph, states, span)
  g isa GeneticData || throw(ArgumentError("PhyloILM requires GeneticData"))
  _validate_samples(g.samples, g.root, graph, length(states), span)
end

# Merge acquisitions and samples in time order. Entry episodes precede
# samples marked -Inf. At a tie, process jumps before the sample. Repeating
# this scan after an edit avoids storing event IDs in the observed data.
struct _LineageEvent
  time::Float64
  episode::EpisodeID
  source::_Source
  sample::Int   # zero for the start of a lineage
end

function _lineage_events(h, links, samples, legacy)
  parents = Dict{EpisodeID,_Source}(l.child => l.source for l in links)
  length(parents) == length(links) || return nothing
  states = copy(h.initial)
  active = fill(-1, length(states))
  entry = legacy ? _initial_sources(h) : [s in h.graph.episode_states for s in states]
  marks = _LineageEvent[]
  sizehint!(marks, length(links) + length(samples) + count(entry))
  for i in eachindex(entry)
    entry[i] || continue
    active[i] = 0
    push!(marks, _LineageEvent(-Inf, EpisodeID(i, 0), nothing, 0))
  end
  k = 1
  for a in 1:length(samples)+1
    time = a <= length(samples) ? samples[a].time : Inf
    while k <= length(h.events) && h.events[k].time <= time
      e = h.events[k]
      i = e.individual
      edge = transition(h.graph, e.transition)
      if edge.acquisition
        child = EpisodeID(i, e.id)
        haskey(parents, child) || return nothing
        source = pop!(parents, child)
        if source !== nothing
          j = source.individual
          1 <= j <= length(states) && j != i && states[j] in h.graph.infectious &&
            active[j] >= 0 && active[j] == source.id || return nothing
        end
        push!(marks, _LineageEvent(e.time, child, source, 0))
        active[i] = e.id
      elseif !legacy && !(edge.to in h.graph.episode_states)
        active[i] = -1
      end
      states[i] = edge.to
      k += 1
    end
    a > length(samples) && break
    s = samples[a]
    i = s.individual
    active[i] >= 0 || return nothing
    push!(marks, _LineageEvent(time, EpisodeID(i, active[i]), nothing, s.id))
  end
  return isempty(parents) ? marks : nothing
end

# In reverse chronological order each observed lineage marks its own
# source before that source's acquisition is processed. Unsampled chains
# connecting two samples stay intact. Other unsampled branches disappear.
function _sampled_ancestry(marks)
  needed = Set{EpisodeID}()
  continues = falses(length(marks))
  for k in reverse(eachindex(marks))
    mark = marks[k]
    if mark.sample != 0
      continues[k] = mark.episode in needed
      push!(needed, mark.episode)
    elseif mark.episode in needed && mark.source !== nothing
      push!(needed, mark.source)
    end
  end
  return needed, continues
end

# Nodes and edges are contiguous in a newly built tree. Avoid scanning the
# dictionaries for the largest existing ID before appending each branch.
function _append_tree_branch!(tree::Tree, source::Int, branch_length::Float64)
  target, edge = length(tree.nodes) + 1, length(tree.branches) + 1
  parent = tree.nodes[source]
  branch = Base.valtype(typeof(tree.branches))(source, target, branch_length)
  child = Base.valtype(typeof(tree.nodes))()
  push!(parent.out, edge)
  push!(child.in, edge)
  tree.nodes[target] = child
  tree.branches[edge] = branch
  return tree
end

function _tree_start_time(h::History, dates)
  isempty(h.events) || return first(h.events).time
  start = Inf
  for t in dates
    isfinite(t) && (start = min(start, t))
  end
  return isfinite(start) ? start : 0.0
end

const _TreeComponent = NamedTuple{(:tree, :leaves, :episodes, :root),
  Tuple{Tree,Dict{Int,Int},Dict{Int,EpisodeID},Float64}}

function _rooted_tree(time, legacy, capacity=0)
  tree = Tree(legacy ? 0.0 : time)
  if capacity > 0
    sizehint!(tree.nodes, capacity + 1)
    sizehint!(tree.branches, capacity)
  end
  addnode!(tree)
  return (tree=tree, leaves=Dict{Int,Int}(), episodes=Dict{Int,EpisodeID}(), root=time)
end

function _genealogy(h, links, samples, root)
  legacy = root === :legacy
  marks = _lineage_events(h, links, samples, legacy)
  marks === nothing && return nothing
  needed, continues = _sampled_ancestry(marks)
  origin = legacy ? _tree_start_time(h, (s.time for s in samples)) : h.window[1]
  trees = _TreeComponent[]
  if root !== :independent
    # PhyloTrees traverses dictionary keys. Preserve the one-pass
    # allocation size so seeded simulations visit nodes in the same order.
    capacity = legacy ? 3 * individuals(h) : length(needed) + 2 * length(samples)
    push!(trees, _rooted_tree(legacy ? origin : root, legacy, capacity))
  end

  # Each episode tracks the component, node and date of its current tip.
  # A transmission splits that lineage. Both episodes continue at the
  # same node. Sampling a continuing lineage adds a zero-length leaf.
  tips = Dict{EpisodeID,Tuple{Int,Int,Float64}}()
  before_tie = empty(tips)
  for k in eachindex(marks)
    mark = marks[k]
    child, source = mark.episode, mark.source
    child in needed || continue
    t = mark.time == -Inf ? origin : mark.time
    if mark.sample != 0
      component, node, previous = tips[child]
      t >= previous || return nothing
      part = trees[component]
      tree = part.tree
      _append_tree_branch!(tree, node, t - previous)
      tied = legacy && haskey(before_tie, child) && previous == t
      if continues[k] || tied
        tied || (tips[child] = (component, length(tree.nodes), t))
        _append_tree_branch!(tree, length(tree.nodes), 0.0)
      end
      part.leaves[mark.sample] = length(tree.nodes)
      part.episodes[mark.sample] = child
    elseif source === nothing
      root === :independent && push!(trees, _rooted_tree(t, false))
      part = last(trees)
      _append_tree_branch!(part.tree, 1, t - part.root)
      tips[child] = (length(trees), length(part.tree.nodes), t)
    else
      # In one-pass data simultaneous recipients of one source share its
      # preceding node. Further events follow the first recipient on a tie.
      position = tips[source]
      tied = legacy && haskey(before_tie, source) && position[3] == t
      component, node, previous = tied ? before_tie[source] : position
      tree = trees[component].tree
      _append_tree_branch!(tree, node, t - previous)
      tips[child] = (component, length(tree.nodes), t)
      if !tied
        legacy && (before_tie[source] = position)
        tips[source] = tips[child]
      end
    end
  end
  return trees
end

"""
    genealogy(fit, draw)
    genealogy(model, history, links; samples=nothing)
    genealogy(model, draw)
    genealogy(history, links, data::GeneticData)

Build the dated forest for a PhyloILM. Each component has a `tree` for
plotting, the `root` date and dictionaries `leaves` and `episodes` mapping
sample IDs to tree nodes and infection episodes. Only ancestors of samples
are retained. Use `replay` to check hazard support for the links.
"""
function genealogy(fit::MCMC{S,PhyloILM}, d::Union{HistoryDraw,EpidemicState}) where S
  state = d isa HistoryDraw ? d.state : d
  h = state.history
  return genealogy(_draw_model(fit,h),h,state.transmissions)
end

function genealogy(m::EpidemicModel{PhyloILM}, h::History, links::AbstractVector{Transmission};
                   samples=nothing)
  m = _bind_samples(m,samples)
  _check_history(m, h)
  return _checked_genealogy(h, links, m.genetics.samples, m.genetics.root)
end

genealogy(m::EpidemicModel{PhyloILM}, draw::HistoryDraw) =
  genealogy(m, draw.history, draw.sources)

function genealogy(h::History, links::AbstractVector{Transmission}, data::GeneticData)
  _validate_samples(data.samples, data.root, h.graph, individuals(h), h.window)
  return _checked_genealogy(h, links, data.samples, data.root)
end

function _checked_genealogy(h, links, samples, root)
  result = _genealogy(h, links, samples, root)
  result === nothing &&
    throw(ArgumentError("Incompatible genealogy. Check source episodes, collection dates and root"))
  return result
end

# A Gaussian step can leave the model's support even when its prior
# density is positive. The built-in models have positive rates and,
# except for JC69 and K80, end with four stationary base frequencies.
function _supported_substitution(family, values)
  all(x -> 0 < x < Inf, values) || return false
  family <: Union{JC69,K80} && return true
  length(values) >= 4 || throw(ArgumentError("Include all four base frequencies"))
  return sum([values[end-i] for i in 3:-1:0]) == 1.
end

function _supported_substitution(model)
  _builtin_substitution(model) || return true
  values = ntuple(i -> getfield(model, i), fieldcount(typeof(model)))
  return _supported_substitution(typeof(model), values)
end

_substitution(model::NASM, p) = _supported_substitution(model) ? model : nothing
function _substitution(f, p)
  model = f(p)
  model isa NASM || model === nothing ||
    throw(ArgumentError("The substitution callback must return a nucleotide model or nothing"))
  return _supported_substitution(model) ? model : nothing
end

function _leaf_sequences(part, sequences::Dict{Int,T}) where T
  return Dict{Int64,T}(node => sequences[id] for (id, node) in part.leaves)
end

# Closed forms for P(t) can lose all significant digits in a difference
# of exponentials. At t = 0, even roundoff of order eps() can give
# contradictory samples positive support or a negative probability.
struct _BranchModel{M<:NASM} <: NASM
  model::M
end
PhyloModels._π(b::_BranchModel) = PhyloModels._π(b.model)

# Uniformization gives a sum of nonnegative terms. Even a symmetric
# matrix exponential can lose tiny off-diagonals when it reconstructs
# nearly equal eigenvalues.
function _short_branch(q, scale, t)
  step = one(q) + q ./ scale
  elapsed = scale * t
  term = total = one(q)
  for k in 1:precision(eltype(step))
    term = (elapsed / k) * (term * step)
    next = total + term
    next == total && return exp(-elapsed) * total
    total = next
  end
  error("Invalid substitution generator for a short branch")
end

function PhyloModels.P(b::_BranchModel, t::Float64)
  p = P(b.model, t)
  iszero(t) && return one(p)
  if _builtin_substitution(b.model)
    if all(i -> p[i,i] > 1 - sqrt(eps(Float64)), 1:4) || minimum(p) < 0.0
      q = Q(b.model)
      scale = -minimum(q)
      iszero(scale) && return one(p)
      scale * t <= 1e-4 && return _short_branch(q, scale, t)
      return typeof(p)(exp(Matrix(q) * t))
    end
  end
  return p
end

function _log_branch(b::_BranchModel, t)
  p = P(b,t)
  if t > 0 && minimum(p) < floatmin(Float64) && _builtin_substitution(b.model)
    q = Q(b.model)
    scale = -minimum(q)
    if scale > 0 && scale*t <= 1e-4
      # The branch probability itself can underflow. Widen only this
      # four-state calculation, then return to ordinary log probabilities.
      wide = _short_branch(Matrix{BigFloat}(q),BigFloat(scale),BigFloat(t))
      return Float64.(log.(wide))
    end
  end
  return log.(p)
end

function _logdot4(weights, values, j)
  peak = -Inf
  for i in 1:4
    peak = max(peak, weights[i] + values[i, j])
  end
  peak == -Inf && return -Inf
  total = 0.0
  for i in 1:4
    total += exp(weights[i] + values[i, j] - peak)
  end
  return peak + log(total)
end

# PhyloModels 0.4 multiplies conditional probabilities. A site on a large
# tree can underflow even when every branch has positive support. Reuse
# the compressed patterns and postorder in log space for that case. True
# contradictions, e.g. distinct bases on a zero-length path, remain -Inf.
function _logspace_pruning!(work, model, frequencies)
  for node in work.order
    edges = work.tree.nodes[node].out
    values = work.calculations[node]
    if isempty(edges)
      values .= log.(values)
      continue
    end
    fill!(values, 0.0)
    for edge in edges
      branch = work.tree.branches[edge]
      p = _log_branch(model, branch.length)
      child = work.calculations[branch.target]
      for j in axes(values, 2), i in 1:4
        values[i, j] += _logdot4(view(p, i, :), child, j)
      end
    end
  end
  root = work.calculations[last(work.order)]
  prior = log.(frequencies)
  return sum(work.multiplicities[j] * _logdot4(prior, root, j) for j in axes(root, 2))
end

_sequence_loglikelihood(::Nothing, model, ::Nothing; matrix_bytes=_GENETIC_MATRIX_BYTES) = -Inf

function _sequence_loglikelihood(tree, substitution, data; matrix_bytes=_GENETIC_MATRIX_BYTES)
  model = _BranchModel(substitution)
  leaf = findfirst(node -> isempty(node.out), tree.nodes)
  if leaf !== nothing && haskey(data, leaf)
    nsites = length(data[leaf])
    # Include one scratch column per site for versions of PhyloModels
    # that store it. A single site sets the minimum working size.
    width = max(1, div(matrix_bytes, 4 * sizeof(Float64) * (length(tree.nodes) + 1)))
    if nsites > width
      return _sequence_loglikelihood_batched(tree, model, data, nsites, width)
    end
  end
  work = PhyloModels.LikelihoodWorkspace(tree, data)
  return _sequence_loglikelihood!(work, model, data)
end

function _sequence_loglikelihood_batched(tree, model, data::Dict{Int64,T}, nsites, width) where T
  leaf_data = Dict{Int64,T}()
  for (id, node) in tree.nodes
    isempty(node.out) || continue
    haskey(data, id) || error("Some leaves are missing sequence data")
    length(data[id]) == nsites || throw(DimensionMismatch("Leaf sequences must have equal lengths"))
    leaf_data[id] = data[id]
  end
  rows = BitMatrix[s.data for s in values(leaf_data)]
  start, result = 1, 0.0
  block = Dict{Int64,T}()
  work = nothing
  while start <= nsites
    columns, counts, start = _pattern_block(rows, start, width)
    n = length(columns)
    if work === nothing || length(work.multiplicities) != n
      block = Dict{Int64,T}(id => T(falses(4, n)) for id in keys(leaf_data))
      work = PhyloModels.LikelihoodWorkspace(tree, block; compress=false)
    end
    for (id, sequence) in block
      source = leaf_data[id].data
      for j in 1:n, k in 1:4
        sequence.data[k, j] = source[k, columns[j]]
      end
    end
    # Both ordinary pruning and the log-space retry use these counts.
    copyto!(work.multiplicities, counts)
    result += _sequence_loglikelihood!(work, model, block)
  end
  return result
end

function _sequence_loglikelihood!(work, model, data)
  score = PhyloModels.loglikelihood!(work, model, data)
  # A long alignment can have a very negative total even when every
  # individual site is represented accurately. Check pattern by pattern.
  limit = floatmin(Float64) / eps(Float64)
  score > log(limit) && return score
  root = work.calculations[last(work.order)]
  frequencies = PhyloModels._π(model)
  for j in axes(root, 2)
    dot(frequencies, view(root, :, j)) >= limit || return _logspace_pruning!(work, model, frequencies)
  end
  return score
end

function _genetic_score(m, h, p, links, cache=nothing)
  _start_genetic_proposal!(cache)
  g = m.genetics
  isempty(g.samples) && throw(ArgumentError("PhyloILM requires sequence observations for scoring"))
  trees = _genealogy(h, links, g.samples, g.root)
  trees === nothing && return -Inf
  model = _substitution(g.substitution, p)
  model === nothing && return -Inf
  return _forest_genetic_score(trees, model, g.sequences, cache)
end


# Date columns and explicit histories use exactly the same ancestry,
# sample dates, sequence data and pruning calculation.
function _genetic_score(m, events::Events, p, net::TransmissionNetwork, cache=nothing)
  h = History(events)
  return _genetic_score(m,h,p,_episode_links(h,net),cache)
end

function _forest_genetic_score(trees, model, sequences, cache)
  if cache !== nothing && _cacheable_substitution(model)
    return _partial_genetic_score!(cache, trees, model, sequences)
  end
  result = 0.0
  for part in trees
    leaves = _leaf_sequences(part, sequences)
    result += _sequence_loglikelihood(part.tree, model, leaves)
  end
  return result
end

_genetic_cache(work, m, draw) = nothing
function _genetic_cache(work, m::EpidemicModel{PhyloILM}, draw)
  if work.genetics === nothing
    cache = work.genetics = _GeneticCache()
    # Start with the accepted forest when the substitution is fixed. A
    # callback will be evaluated at its usual proposal and replay sites.
    if _cacheable_substitution(m.genetics.substitution)
      _genetic_score(m, draw.history, draw.parameters, draw.sources, cache)
      _finish_genetic_proposal!(cache, true)
    end
  end
  return work.genetics
end

# PhyloModels 0.4 simulates using columns of P. Its pruning recursion uses
# rows, P[parent, child]. These agree for symmetric models. For unequal
# stationary frequencies, use the rows to keep simulation and scoring aligned.
function _simulate_sequences(rng, ::Type{T}, tree, model, n) where T
  branches = _BranchModel(model)
  if model isa Union{JC69,K80}
    return PhyloModels.simulate(rng, T, tree, branches, n)
  end
  order = postorder(tree)
  data = Dict{Int64,T}(last(order) => rand(rng, T, model, n))
  for node in Iterators.drop(Iterators.reverse(order), 1)
    edge = tree.branches[first(tree.nodes[node].in)]
    parent = data[edge.source].data
    p = P(branches, edge.length)
    rows = [Weights(collect(p[i, :])) for i in 1:4]
    child = falses(4, n)
    for j in 1:n
      state = findfirst(view(parent, :, j))
      child[sample(rng, 1:4, rows[state]), j] = true
    end
    data[node] = T(child)
  end
  return data
end

"""
    observe([rng,] simulation, samples::AbstractVector{SequenceSample};
            seq_len, sequence_type=RNASeq)

Simulate the sampled sequences on a completed PhyloILM history. Returns
`GeneticData` for use in a new model, without the history or sources.
Collection dates are supplied by the caller and conditioned upon.
"""
function observe(rng::AbstractRNG, sim::Simulation{DiseaseGraph}, samples::AbstractVector{SequenceSample};
                 seq_len::Integer, sequence_type::Type=RNASeq)
  sim.model isa EpidemicModel{PhyloILM} || throw(ArgumentError("Use a PhyloILM for sequences"))
  sim.history === nothing && throw(ArgumentError("Call simulate! before observe"))
  return _observe_sequences(rng,sim.model.genetics,sim.history,sim.sources,sim.parameters,
                            samples;seq_len=seq_len,sequence_type=sequence_type)
end

function _observe_sequences(rng, g, h, links, p, samples; seq_len::Integer, sequence_type::Type=RNASeq)
  sequence_type in (RNASeq, DNASeq) || throw(ArgumentError("Use RNASeq or DNASeq"))
  seq_len >= 0 || throw(ArgumentError("Sequence length must be nonnegative"))
  all(s -> s.sequence === nothing, samples) || throw(ArgumentError("Supply collection dates only"))
  rows = _ordered_samples(samples)
  _validate_samples(rows, g.root, h.graph, individuals(h), h.window)
  trees = _checked_genealogy(h, links, rows, g.root)
  model = _substitution(g.substitution, p)
  model === nothing && throw(ArgumentError("Unsupported substitution parameters"))
  observed = Dict{Int,sequence_type}()
  for part in trees
    sequences = _simulate_sequences(rng, sequence_type, part.tree, model, Int(seq_len))
    for (id, node) in part.leaves
      observed[id] = sequences[node]
    end
  end
  data = [SequenceSample(s.id, s.individual, s.time, observed[s.id]) for s in rows]
  return GeneticData(g.substitution, data; root=g.root)
end

observe(sim::Simulation{DiseaseGraph}, samples::AbstractVector{SequenceSample}; kwargs...) =
  observe(_default_rng(), sim, samples; kwargs...)

# At fixed dates and parameters, all other source probabilities cancel
# between candidate parents. The genetic score need not factor by child.
function _genetic_source_logs(m, h, p, links, child, logs, cache=nothing,
                              target=GeneticTarget(); current_score=nothing)
  proposed = copy(links)
  index = findfirst(l -> l.child == child, links)
  index === nothing && throw(ArgumentError("Missing source for $child"))
  scores = Vector{Float64}(undef,length(logs))
  # A standalone posterior query has no sampler workspace. Keep one
  # local reference forest for all alternatives to this parent, without
  # changing the accepted cache of a running chain.
  private = cache === nothing && length(logs) > 1
  private && (cache = _GeneticCache())
  for (k, (source, _)) in enumerate(logs)
    if current_score !== nothing && source == links[index].source
      scores[k] = current_score
    else
      proposed[index] = Transmission(child, source)
      scores[k] = _genetic_score(m, h, p, proposed, cache)
      private && _finish_genetic_proposal!(cache,isfinite(scores[k]))
    end
  end
  # Center before adding the source odds, which can be very small
  # compared with a common log likelihood for a long alignment.
  peak = maximum(scores)
  isfinite(peak) || throw(ArgumentError("No parent compatible with the sequences for $child"))
  terms = similar(logs)
  for (k, (source, weight)) in enumerate(logs)
    terms[k] = _SourceLog(source, weight + _sequence_term(target, scores[k] - peak))
  end
  return _normalize_origins!(terms)
end

"""
    source_probabilities(model::EpidemicModel{PhyloILM}, history, parameters;
                         sources)

Conditional parent probabilities for each acquisition, **holding all other
links fixed** at the supplied assignments. Drawing independently from the
different rows would generally change the joint distribution.
"""
function source_probabilities(m::EpidemicModel{PhyloILM}, h::History, p=NamedTuple();
                              sources=nothing)
  _check_history(m, h)
  cache = _GeneticCache()
  sources isa AbstractVector{Transmission} && isfinite(_source_score(m, h, p, sources)) &&
    isfinite(_genetic_score(m, h, p, sources, cache)) ||
    throw(ArgumentError("Supply supported episode links in sources"))
  _finish_genetic_proposal!(cache,true)
  probabilities = Dict{EpisodeID,_SourceWeights}()
  _each_source(m, h, p) do child, logs
    terms = _genetic_source_logs(m, h, p, sources, child, logs, cache)
    probabilities[child] = _SourceWeights(source => exp(value) for (source, value) in terms)
    return true
  end
  return probabilities
end

# Iterated sampling-importance-resampling for a single parent. The
# current parent fills one slot. All other slots are independent draws
# from q, a half-uniform mixture with the epidemic probabilities p.
# Given this pool the probability of choosing a slot is proportional to
# (p/q) * L^power. Combine duplicates before evaluating the weights.
function _parent_pool(rng, logs, current, proposals)
  n = length(logs)
  (proposals == 0 || proposals >= n-1) && return logs
  proposal = [k => _mixed_origin(last(logs[k]),n,0.5) for k in eachindex(logs)]
  counts = zeros(Int,n)
  counts[findfirst(pair -> first(pair) == current,logs)] = 1
  for _ in 1:proposals
    index, _ = _draw_origin(rng,proposal)
    counts[index] += 1
  end
  pool = _SourceLog[]
  for k in eachindex(logs)
    counts[k] == 0 && continue
    source, logp = logs[k]
    push!(pool, source => log(counts[k]) + logp - last(proposal[k]))
  end
  return pool
end

# Selection must be independent of the current parent assignments.
# Hold every other edge fixed when evaluating the conditional weights.
function _resample_parent(rng, m, draw, cache, target, k, proposals)
  h, p = draw.history, draw.parameters
  child = draw.sources[k].child
  i = child.individual
  ordinal = 0
  for e in acquisitions(h, i)
    ordinal += 1
    e.id == child.id && break
  end
  request = (person=i, episode=ordinal, ordinals=zeros(Int, individuals(h)))
  links = copy(draw.sources)
  _each_source(m, h, p, request) do episode, logs
    length(logs) == 1 && return true
    if m isa EpidemicModel{PhyloILM}
      pool = _parent_pool(rng,logs,links[k].source,proposals)
      length(pool) == 1 && return true
      terms = _genetic_source_logs(m, h, p, links, episode, pool, cache, target;
                                   current_score=draw.score.genetic)
    else
      terms = logs
    end
    origin, _ = _draw_origin(rng, terms)
    links[k] = Transmission(episode, origin)
    return true
  end
  if links[k] == draw.sources[k]
    _finish_genetic_proposal!(cache, false)
    return draw
  end
  s = draw.score
  # Rebuild only the chosen tree for the accepted cache. Keeping a
  # pruning frame per candidate can exhaust memory on long alignments.
  score = HistoryScore(s.epidemic, _source_score(m, h, p, links), s.observation,
                       s.prior, m isa EpidemicModel{PhyloILM} ? _genetic_score(m, h, p, links, cache) : 0.0)
  return HistoryDraw(h, p, links, score)
end
