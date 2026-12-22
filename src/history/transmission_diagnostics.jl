# Episode IDs belong to a single history. Use a person's acquisition
# number for comparisons across histories. Number zero marks entry.
const _EpisodeKey = Tuple{Int,Int}
const _outside = (0, 0)

struct _ParentRun
  first::Int
  last::Int
  source::_EpisodeKey
end

struct _TransmissionTrace
  sweeps::Vector{Int}
  introductions::Vector{Int}
  acquisitions::Vector{Int}
  runs::Dict{_EpisodeKey,Vector{_ParentRun}}
end

_TransmissionTrace() = _TransmissionTrace(Int[], Int[], Int[], Dict{_EpisodeKey,Vector{_ParentRun}}())

function _record_links!(trace, sweep, draw)
  h = draw.history
  links = getfield(draw, :sources)
  links isa TransmissionNetwork && (links = _episode_links(h, links))
  push!(trace.sweeps, sweep)
  push!(trace.introductions, count(t -> t.source === nothing, links))
  push!(trace.acquisitions, length(links))
  index = length(trace.sweeps)
  counts = zeros(Int, individuals(h))
  number = Dict{Int,Int}(0 => 0)
  for e in acquisitions(h)
    counts[e.individual] += 1
    number[e.id] = counts[e.individual]
  end
  key(x) = (x.individual, number[x.id])
  for t in links
    runs = get!(() -> _ParentRun[], trace.runs, key(t.child))
    parent = t.source === nothing ? _outside : key(t.source)
    if !isempty(runs) && last(runs).last == index-1 && last(runs).source == parent
      runs[end] = _ParentRun(last(runs).first, index, parent)
    else
      push!(runs, _ParentRun(index, index, parent))
    end
  end
  return nothing
end

# Gaps are evidence about occurrence. Do not count an apparent change in
# parent across a gap as a switch of an observed transmission assignment.
function _parent_counts(trace, child)
  n = length(trace.sweeps)
  counts = Dict{_EpisodeKey,Int}()
  previous = -1
  present = switches = changes = 0
  for run in get(trace.runs, child, _ParentRun[])
    if previous == run.first - 1
      switches += 1
    else
      changes += (previous > 0) + (run.first > 1)
    end
    duration = run.last - run.first + 1
    counts[run.source] = get(counts, run.source, 0) + duration
    present += duration
    previous = run.last
  end
  changes += (0 < previous < n)
  return (counts=counts, present=present, switches=switches, changes=changes)
end

function _distribution_gap(x, y)
  diff = 0.0
  for k in union(keys(x.counts), keys(y.counts))
    diff += abs(get(x.counts,k,0)/x.present - get(y.counts,k,0)/y.present)
  end
  return min(1.0, diff/2)
end

function _source_conflict(results, threshold)
  here = filter(r -> r.present >= threshold, results)
  length(here) >= 2 || return missing, missing
  distance = gap = 0.0
  for i in 1:length(here), j in 1:(i-1)
    x, y = here[i], here[j]
    d = abs(get(x.counts,_outside,0)/x.present - get(y.counts,_outside,0)/y.present)
    gap = max(gap, d)
    distance = max(distance, _distribution_gap(x,y))
  end
  return distance, gap
end

# Count joint patterns on overlapping stretches only. Marginal external
# probabilities cannot tell us how often two children share a parent.
function _pair_counts(trace, a, b, track_parents)
  common = track_parents ? Dict{_EpisodeKey,Int}() : nothing
  x = get(trace.runs, a, _ParentRun[])
  y = get(trace.runs, b, _ParentRun[])
  i = j = 1
  present = shared = external = forward = reverse = 0
  while i <= length(x) && j <= length(y)
    u, v = x[i], y[j]
    n = max(0, min(u.last,v.last) - max(u.first,v.first) + 1)
    present += n
    forward += v.source == a ? n : 0
    reverse += u.source == b ? n : 0
    if n > 0 && u.source == v.source
      if u.source == _outside
        external += n
      else
        shared += n
        track_parents && (common[u.source] = get(common,u.source,0) + n)
      end
    end
    i += u.last <= v.last
    j += v.last <= u.last
  end
  return (present=present, shared=shared, external=external, forward=forward, reverse=reverse,
          common=common)
end

# Both chains may agree that two recipients share a local parent, yet
# disagree about who that parent is. Keep the strongest opposing gaps
# for two distinct parents in the same comparison. Include split and
# external assignments in the denominator whenever both episodes exist.
function _shared_conflict(counts, a, b, threshold, eligible=nothing)
  best, row = 0.0, nothing
  for j in 2:length(counts), i in 1:(j-1)
    x, y = counts[i], counts[j]
    min(x.present,y.present) >= threshold || continue
    isempty(x.common) && continue
    isempty(y.common) && continue
    up = down = 0.
    first_parent = second_parent = _outside
    for key in union(keys(x.common),keys(y.common))
      eligible === nothing || eligible(key) || continue
      change = get(x.common,key,0)/x.present - get(y.common,key,0)/y.present
      if change > up || (change == up && key < first_parent)
        up, first_parent = change, key
      elseif -change > down || (-change == down && key < second_parent)
        down, second_parent = -change, key
      end
    end
    if min(up,down) > best
      best = min(up,down)
      row = (a..., b..., i, j, x.present, y.present,
             first_parent..., second_parent..., up, down, best)
    end
  end
  return row
end

function _pair_screen(traces, candidates, threshold, shared_parents=nothing)
  direction = shared_parents !== nothing
  pairs = if direction
    DataFrame(person1=Int[], episode1=Int[], person2=Int[], episode2=Int[],
              forward_chain=Int[], reverse_chain=Int[], forward_n=Int[], reverse_n=Int[],
              forward_gap=Float64[], reverse_gap=Float64[], contrast=Float64[])
  else
    DataFrame(person1=Int[], episode1=Int[], person2=Int[], episode2=Int[],
              shared_chain=Int[], external_chain=Int[], shared_n=Int[], external_n=Int[],
              shared_gap=Float64[], external_gap=Float64[], contrast=Float64[])
  end
  for i in 1:length(candidates), j in 1:(i-1)
    a, b = minmax(candidates[i], candidates[j])
    counts = [_pair_counts(t, a, b, direction) for t in traces]
    if direction
      common = _shared_conflict(counts,a,b,threshold)
      common === nothing || push!(shared_parents,common)
    end
    best, row = 0.0, nothing
    for (c,x) in enumerate(counts), (d,y) in enumerate(counts)
      min(x.present,y.present) >= threshold || continue
      left = direction ? x.forward/x.present - y.forward/y.present : x.shared/x.present - y.shared/y.present
      right = direction ? y.reverse/y.present - x.reverse/x.present : y.external/y.present - x.external/x.present
      delta = min(left, right)
      if delta > best
        row = (a..., b..., c, d, x.present, y.present, left, right, delta)
        best = delta
      end
    end
    row === nothing || push!(pairs, row)
  end
  return sort!(pairs, :contrast; rev=true)
end

function _link_tables(traces, max_cases, min_present)
  max_cases >= 0 || throw(ArgumentError("Use a nonnegative max_cases"))
  min_present > 0 || throw(ArgumentError("Use a positive min_present"))
  trace = DataFrame(chain=Int[], sweep=Int[], acquisitions=Int[], introductions=Int[])
  chains = DataFrame(chain=Int[], draws=Int[], minimum=Int[], maximum=Int[], increases=Int[],
                     decreases=Int[], parent_switches=Int[], occurrence_switches=Int[])
  introductions = DataFrame(chain=Int[], introductions=Int[], draws=Int[], probability=Float64[])
  overlap = DataFrame(chain1=Int[], chain2=Int[], shared_mass=Float64[], distance=Float64[])
  histograms = [(counts=countmap(t.introductions), present=length(t.sweeps)) for t in traces]
  episodes = DataFrame(chain=Int[], person=Int[], episode=Int[], present=Int[],
                        occurrence=Float64[], external=Union{Float64,Missing}[],
                        parent_switches=Int[], occurrence_switches=Int[])
  parents = DataFrame(chain=Int[], person=Int[], episode=Int[], source=Int[],
                       source_episode=Int[], draws=Int[], probability=Float64[])
  conflicts = DataFrame(person=Int[], episode=Int[], comparable_chains=Int[],
                        occurrence_gap=Union{Float64,Missing}[], source_gap=Union{Float64,Missing}[],
                        external_gap=Union{Float64,Missing}[])
  for (c,t) in enumerate(traces)
    for j in eachindex(t.sweeps)
      push!(trace, (c, t.sweeps[j], t.acquisitions[j], t.introductions[j]))
    end
    for k in sort!(collect(keys(histograms[c].counts)))
      frequency = histograms[c].counts[k]
      push!(introductions, (c,k,frequency,frequency/length(t.sweeps)))
    end
    for j in 1:(c-1)
      tv = _distribution_gap(histograms[j],histograms[c])
      push!(overlap, (j,c,1-tv,tv))
    end
    steps = diff(t.introductions)
    push!(chains, (c, length(t.sweeps), extrema(t.introductions)...,
                   count(s -> s > 0, steps), count(s -> s < 0, steps), 0, 0))
  end
  children = Set{_EpisodeKey}()
  for t in traces
    union!(children, keys(t.runs))
  end
  shortlist = Tuple{Float64,_EpisodeKey}[]
  origins = similar(shortlist)
  for child in sort!(collect(children))
    counts = [_parent_counts(t, child) for t in traces]
    occurrence = [r.present/length(t.sweeps) for (r,t) in zip(counts,traces)]
    for (c,r) in enumerate(counts)
      external = r.present == 0 ? missing : get(r.counts,_outside,0)/r.present
      push!(episodes,(c, child..., r.present, occurrence[c], external, r.switches, r.changes))
      chains.parent_switches[c] += r.switches
      chains.occurrence_switches[c] += r.changes
      for k in sort!(collect(keys(r.counts)))
        push!(parents,(c, child..., k..., r.counts[k], r.counts[k]/r.present))
      end
    end
    comparable = count(r -> r.present >= min_present, counts)
    gap = length(traces) > 1 ? maximum(occurrence) - minimum(occurrence) : missing
    tv, outside = _source_conflict(counts, min_present)
    push!(conflicts, (child..., comparable, gap, tv, outside))
    ismissing(outside) || push!(shortlist, (-outside, child))
    ismissing(tv) || push!(origins, (-tv, child))
  end
  candidates(x) = last.(sort!(x)[1:min(max_cases,length(x))])
  pairs = _pair_screen(traces, candidates(shortlist), min_present)
  shared = DataFrame(person1=Int[], episode1=Int[], person2=Int[], episode2=Int[],
                     chain1=Int[], chain2=Int[], n1=Int[], n2=Int[],
                     source1=Int[], source_episode1=Int[], source2=Int[], source_episode2=Int[],
                     gap1=Float64[], gap2=Float64[], contrast=Float64[])
  directions = _pair_screen(traces, candidates(origins), min_present, shared)
  sort!(shared, :contrast; rev=true)
  return (trace=trace, chains=chains, introductions=introductions, overlap=overlap,
          episodes=episodes, parents=parents, conflicts=conflicts, pairs=pairs,
          directions=directions, shared_parents=shared)
end

"""
    transmission_diagnostics(fit; burnin=1, thin=1, max_cases=24, min_present=1)

Compare retained TNILM or PhyloILM assignments. Count only acquisitions
during follow-up. Entry cases can transmit, but are not new introductions.
A child or source is indexed by person and acquisition number. Source
`(0, 0)` means an external origin and `(j, 0)` means person j at entry.

* `trace` and `chains` track the number of introductions and its increases
  and decreases between consecutive retained draws.
* `introductions` gives a histogram of these counts by chain. `overlap`
  compares each pair of histograms. Their shared probability mass runs
  from zero for disjoint counts to one for identical distributions.
  Its complement is the total variation distance.
* `episodes` separates occurrence from external probability given occurrence.
  `parents` lists observed origins conditional on occurrence. Parent switches
  require an episode in both adjacent draws. Disappearance and reappearance
  count as occurrence switches.
* `conflicts` reports the largest difference in occurrence and external
  probabilities between chains. `source_gap` is the largest total variation
  distance (half the sum of absolute probability differences) between
  conditional parent distributions. Compare sources only for chains with
  at least `min_present` observations of the episode.
* `pairs` screens up to `max_cases` episodes ranked by external probability
  differences. For each pair, compare chains conditional on both episodes
  occurring at least `min_present` times together. Keep opposing differences
  in the fractions sharing a local parent and both being introductions.
  `contrast` is the smaller difference for the strongest such comparison.
* `directions` instead ranks episodes by `source_gap` and checks opposing
  transmission directions on up to `max_cases` of them. Forward means
  person 1 infected person 2, reverse means person 2 infected person 1.
* `shared_parents` uses that same shortlist. Chain 1 gives more weight to
  both recipients sharing source 1. Chain 2 gives more to both sharing
  source 2. Each gap conditions on both recipients acquiring infection.
  The contrast is the smaller gap. Both alternatives are local episodes.

These are descriptive checks. Short chains, rare episodes and many possible
parents can give large differences by chance. Chains stuck in the same
region can agree. A missing comparison differs from a measured zero.
"""
function transmission_diagnostics(fit::MCMC{S,M}; burnin::Integer=1, thin::Integer=1,
                                  max_cases::Integer=24, min_present::Integer=1) where {S,M}
  M === ILM && throw(ArgumentError("Transmission diagnostics require retained sources"))
  traces = [_TransmissionTrace() for _ in fit.markov_chains]
  for (c, sweep, draw) in _retained(fit, burnin, thin)
    _record_links!(traces[c], sweep, draw)
  end
  return _link_tables(traces, max_cases, min_present)
end
