"""
    HistoryScore

Separate log contributions to a saved draw. `sum(score)` gives the target
log density. Proposal corrections are never stored. A marginalized source
or absent genetic term contributes zero.
"""
struct HistoryScore
  epidemic::Float64
  source::Float64
  observation::Float64
  prior::Float64
  genetic::Float64
end

_marginal(s::HistoryScore) = s.epidemic + s.observation + s.prior + s.genetic
Base.sum(s::HistoryScore) = _marginal(s) + s.source
function Base.isapprox(a::HistoryScore, b::HistoryScore; kwargs...)
  return all(k -> isapprox(getfield(a, k), getfield(b, k); kwargs...), fieldnames(HistoryScore))
end
_with_source(s::HistoryScore, v) = HistoryScore(s.epidemic, v, s.observation, s.prior, s.genetic)
