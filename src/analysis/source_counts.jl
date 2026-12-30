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
  children = empty(cohort)
  for event in acquisitions(h)
    event.time > cutoff && break
    push!(children,event.id)
    if (isnothing(from) || from < event.time) && event.time <= to
      push!(cohort,event.id)
    end
  end
  return (origins=cohort,ids=children,denominator=length(cohort))
end

# Scaling first keeps the denominator finite. Without an origin prior
# these counts require no per-pair logarithms or exponentials.
function _cohort_probability(rates,origins,::typeof(_source_rates))
  peak = maximum(last,rates)
  part = total = 0.
  for (source,value) in rates
    weight = value/peak
    total += weight
    _in_cohort(origins,source) && (part += weight)
  end
  return part/total
end
function _cohort_probability(logs,origins,::typeof(_source_logs))
  probability = 0.
  for (source,logp) in logs
    _in_cohort(origins,source) && (probability += exp(logp))
  end
  return min(1.,probability)
end

function _each_child_probability(visit,reader,d,definition)
  weights = reader.model.tnprior === nothing ? _source_rates : _source_logs
  _read_sources(reader,d,definition.ids,weights) do _,rows
    visit(_cohort_probability(rows,definition.origins,weights))
    return true
  end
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
function _add_child!(mass,p)
  iszero(p) && return
  push!(mass,0.)
  @inbounds for j in length(mass):-1:2
    mass[j] = mass[j]*(1-p) + mass[j-1]*p
  end
  mass[1] *= 1-p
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

function _multi_source_answer(fit,d,q::_SourceCount,method,reader,mixture=nothing,logweight=0.)
  definition = _count_definition(fit,d.history,q)
  iszero(definition.denominator) && return missing
  if method === :draw
    children = count(d.sources) do link
      (isnothing(definition.ids) || link.child.id in definition.ids) &&
        _in_cohort(definition.origins,link.source)
    end
    return children/definition.denominator
  end
  mixture === nothing || push!(empty!(mixture.mass),1.)
  total = Ref(0.)
  _each_child_probability(reader,d,definition) do probability
    total[] += probability
    mixture === nothing || _add_child!(mixture.mass,probability)
    return nothing
  end
  mixture === nothing || _pool_count!(mixture,definition.denominator,logweight)
  return total[]/definition.denominator
end
