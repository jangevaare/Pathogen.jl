# The four standard RiskFunctions constructors have one acquisition
# transition. Materialize the contributions for that transition when a
# one-pass TN or Phylo fit needs the whole column at the acquisition.
# A callback may read an untyped covariate. Keep the cache lookup and
# all subsequent additions concrete even when Julia cannot infer its type.
function _course_pair(rf, rp, pop, i, j)
  value = rf.susceptibility(rp.susceptibility, pop, i) *
          rf.infectivity(rp.infectivity, pop, i, j) *
          rf.transmissibility(rp.transmissibility, pop, j)
  return Float64(value)::Float64
end

struct _CoursePair{R,B,C}
  rf::R
  columns::B
  cache::C
end

function (w::_CoursePair)(p, pop, i, j, states, period)
  cached = w.cache === nothing ? nothing : w.cache.internal[j,i]
  if cached === nothing
    cached = _course_pair(w.rf, p.risk, pop, i, j)
    w.cache === nothing || (w.cache.internal[j,i] = cached)
  end
  w.columns === nothing || (w.columns.internal[j,i] = cached)
  return cached
end

# This is an unbounded, homogeneous specialization for a continuing
# simulation or for replay conditional on the first finite event. A
# conventional fit has no source columns and needs no pair cache.
function _course_process(rates, rf, pop, initial, tr, cache=nothing)
  return (graph=rates.graph, rates=_course_rates(rf, tr, cache),
          initial=initial, population=pop, changes=(), window=(-Inf,Inf), conditioning=:legacy)
end

function _clear_sources!(tr::TransmissionRates)
  fill!(tr.external, 0.0)
  fill!(tr.internal, 0.0)
  return tr
end
_clear_sources!(::Nothing) = nothing

function initialize(::Type{EventRates}, tr, states, pop, rf::RiskFunctions{T}, rp) where T
  rates = EventRates{T}(length(states))
  _clear_sources!(tr)
  m = _course_process(rates, rf, pop, states, tr)
  work = (states=states, infectious=Int[])
  _fill_table!(rates.table, m, (risk=rp,), work, 1)
  return rates
end

function initialize(::Type{TransmissionRates}, states, pop, rf, rp)
  tr = TransmissionRates(length(states))
  initialize(EventRates, tr, states, pop, rf, rp)
  return tr
end
