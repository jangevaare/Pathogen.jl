# The conditional probability can underflow before taking its logarithm.
function _first_jump(rate, total)
  fraction = rate / total
  return fraction < floatmin(Float64) ? log(rate) - log(total) : log(fraction)
end

# This iterator is the ordered view of a one-pass History. Cache the
# permutation when the dates stay fixed over several parameter updates.
struct _ColumnEvents{S}
  times::Vector{Float64}
  order::Vector{Int}
  n::Int
  ties::Symbol
end

function _ordered_events(work, events::Events{S}) where S
  order = _event_order!(work, events)
  return _ColumnEvents{S}(work.course.event_times, order, individuals(events), :course)
end

@inline function Base.iterate(h::_ColumnEvents{S}, cursor=1) where S
  while cursor <= length(h.order)
    id = h.order[cursor]
    t = h.times[id]
    cursor += 1
    t == -Inf && continue
    isnan(t) && break
    edge = _course(S)[fld(id - 1, h.n)+1]
    return Event(id, mod1(id, h.n), edge.name, t), cursor
  end
  return nothing
end

function loglikelihood(rp::RiskParameters{T},
                       rf::RiskFunctions{T},
                       events::Events{T},
                       pop::Population,
                       starting_states::DiseaseStates;
                       loglikelihood_output::Bool=true,
                       transmission_rates_output::Bool=true,
                       transmissions_output::Bool=true,
                       early_decision_value::Float64=-Inf,
                       transmission_rate_cache::Union{Nothing, TransmissionRateCache}=nothing,
                       workspace::Union{Nothing, LikelihoodWorkspace{T}}=nothing) where T <: DiseaseStateSequence
  n = individuals(pop)
  length(starting_states) == individuals(events) == n || throw(DimensionMismatch("Population, states and events must have equal lengths"))
  valid_states = convert(Tuple, T)
  all(state -> state in valid_states, starting_states) || throw(ArgumentError("Invalid initial disease state"))
  # A score without source outputs needs only per-person exits. An
  # explicit pair cache still memoizes rates at fixed parameters.
  work = workspace === nothing ? LikelihoodWorkspace(T, n, transmission_rates_output ? TNILM : ILM) : workspace
  length(work.states) == n || throw(DimensionMismatch("Likelihood workspace size differs from population"))
  buffer = work.course
  rates = buffer.event_rates
  tr = transmission_rates_output ? _clear_sources!(buffer.transmission_rates) : nothing
  empty!(buffer.transmissions)
  records = transmissions_output && (workspace === nothing || buffer.transmission_rates !== nothing) ? buffer.transmissions : nothing
  m = _course_process(rates, rf, pop, starting_states, tr, transmission_rate_cache)
  h = _ordered_events(work, events)
  # Partial log densities cannot safely bound the final score. The
  # early_decision_value keyword remains accepted but does not prune.
  ll = _sweep_logdensity!(work, m, h, (risk=rp,), rates.table;
                          record=records, score=loglikelihood_output)
  buffer.rate_total[] = _table_total(rates.table)
  return loglikelihood_output ? ll : nothing, transmission_rates_output ? tr : nothing, records
end
