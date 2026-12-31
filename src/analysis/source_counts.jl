function _cohort_question_limits(fit,q)
  from,to,cutoff = q.from,q.to,q.cutoff
  stop = cutoff === nothing ? _summary_end(fit) : cutoff
  upper = to === nothing ? stop : to
  upper <= stop && (from === nothing || from < upper) ||
    throw(ArgumentError("Use an increasing cohort interval ending on or before the cutoff"))
  return from,upper,stop
end

# Which children can be counted, which origins qualify, and how many
# episodes share the count? Entry episodes may be parents but are never
# in a cohort of follow-up acquisitions.
_count_definition(fit,h,q::IntroductionCount) = (origins=nothing,ids=nothing,denominator=1)
_in_cohort(::Nothing,origin) = origin === nothing
_in_cohort(cohort,origin) = origin !== nothing && origin.id in cohort
function _count_definition(fit,h,q::ReproductionNumber)
  from,to,cutoff = _cohort_question_limits(fit,q)
  # Occurrence IDs are unique across the entire history. Zero identifies
  # entry episodes and is never among the dated acquisitions.
  cohort = _id_bitmap_size(h.events) === nothing ? Set{Int}() : BitSet()
  # A full window needs no child filter. This also lets a dense
  # source calculation follow the current infectious roster.
  children = cutoff < last(h.window) ? empty(cohort) : nothing
  for event in acquisitions(h)
    event.time > cutoff && break
    children === nothing || push!(children,event.id)
    if (isnothing(from) || from < event.time) && event.time <= to
      push!(cohort,event.id)
    end
  end
  return (origins=cohort,ids=children,denominator=length(cohort))
end

# Retain both probabilities. A count with probability 1e-20 can still
# occur even though its complement has rounded to 1.
function _cohort_probabilities(rows,origins,weights)
  direct = weights === _source_rates
  if direct && origins === nothing
    # For introductions the outside source is always first if present.
    # Sum the remaining rates directly unless their total overflows.
    source,external = first(rows)
    source === nothing || return 0.,1.
    length(rows) == 1 && return 1.,0.
    internal = sum(last,@view rows[2:end])
    total = external + internal
    isfinite(total) && return external/total,internal/total
  end
  peak = direct ? maximum(last,rows) : 1.
  inside = outside = 0.
  for (source,value) in rows
    mass = direct ? value/peak : exp(value)
    if _in_cohort(origins,source)
      inside += mass
    else
      outside += mass
    end
  end
  total = inside + outside
  return inside/total,outside/total
end

# A posterior count has two distinct summaries. The draw table records
# its conditional mean. To recover its distribution, convolve the same
# children's Bernoulli probabilities before averaging over histories.
mutable struct _CountMixture
  mass::Vector{Float64}
  totals::Dict{Float64,Float64}
  peak::Float64
end
_CountMixture() = _CountMixture(Float64[],Dict{Float64,Float64}(),-Inf)

# Move backwards so that each child increases the count at most once.
function _add_child!(mass,p,other)
  iszero(p) && return
  push!(mass,0.)
  @inbounds for j in length(mass):-1:2
    mass[j] = mass[j]*other + mass[j-1]*p
  end
  mass[1] *= other
end

# Missing cohorts contribute nothing. The denominator can differ across
# draws, so divide the count by this draw's cohort size before pooling.
# Chains all have the same weight. For particles, preserve even a cohort
# whose entire probability is too small to represent in ordinary units.
function _pool_count!(mixture,denominator,logweight)
  totals = mixture.totals
  if logweight > mixture.peak
    # Keep every contribution relative to the largest eligible weight.
    ratio = exp(mixture.peak-logweight)
    iszero(ratio) && empty!(totals)
    for (k,v) in totals
      totals[k] = v*ratio
    end
    mixture.peak = logweight
  end
  weight = exp(logweight-mixture.peak)
  iszero(weight) && return
  for (j,p) in enumerate(mixture.mass)
    iszero(p) && continue
    x = (j-1)/denominator
    totals[x] = get(totals,x,0.) + weight*p
  end
end

function _sampled_answer(fit,d,q::_SourceCount)
  definition = _count_definition(fit,d.history,q)
  iszero(definition.denominator) && return missing
  children = count(d.sources) do link
    (isnothing(definition.ids) || link.child.id in definition.ids) &&
      _in_cohort(definition.origins,link.source)
  end
  return children/definition.denominator
end

# Each cutoff selects a prefix of the same ordered acquisitions. A
# single traversal can evaluate sources for the longest prefix.
# The unfiltered case (ids === nothing) covers every acquisition.
function _conditional_counts!(out,fit,d,requests,reader,logweight)
  definitions = map(requests) do request
    (;index,question,mixture) = request
    definition = _count_definition(fit,d.history,question)
    out[index] = iszero(definition.denominator) ? missing : 0.
    mixture === nothing || push!(empty!(mixture.mass),1.)
    return (;index,mixture,definition...)
  end
  longest = nothing
  for def in definitions
    iszero(def.denominator) && continue
    if longest === nothing || def.ids === nothing || length(def.ids) > length(longest.ids)
      longest = def
    end
    longest.ids === nothing && break
  end
  longest === nothing && return
  weights = reader.model.tnprior === nothing ? _source_rates : _source_logs
  _read_sources(reader,d,longest.ids,weights) do child,rows
    foreach(definitions) do def
      iszero(def.denominator) && return
      def.ids === nothing || child.id in def.ids || return
      p,other = _cohort_probabilities(rows,def.origins,weights)
      out[def.index] += p
      def.mixture === nothing || _add_child!(def.mixture.mass,p,other)
      return nothing
    end
    return true
  end
  for def in definitions
    iszero(def.denominator) && continue
    out[def.index] /= def.denominator
    def.mixture === nothing || _pool_count!(def.mixture,def.denominator,logweight)
  end
end
