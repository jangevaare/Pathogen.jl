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

"""
A supported draw of the history, parameters, any retained links and the
five contributions to the target. Treat the contents as read-only.
"""
struct HistoryDraw{P,L,H}
  history::H
  parameters::P
  sources::L
  score::HistoryScore
end

# In a single-pass course, keep only the date columns and sparse person
# network. Expand to the usual history and episode IDs on request.
function Base.getproperty(d::HistoryDraw{P,L,H}, name::Symbol) where {P,L,H<:Events}
  name === :history && return History(getfield(d, :history))
  if name === :sources
    net = getfield(d, :sources)
    return net === nothing ? nothing : _episode_links(d.history, net)
  end
  return getfield(d, name)
end

# A chain's proposal settings never live in its saved draws.
mutable struct _CourseTuning
  network_logprobabilities::Union{Nothing,Vector{Float64}}
  Σrp::OnlineStats.CovMatrix
  Σsm::Union{Nothing,OnlineStats.CovMatrix}
  adapted_Σrp::Union{Nothing,Matrix{Float64}}
  adapted_Σsm::Union{Nothing,Matrix{Float64}}
  needs_replay::Bool
end

mutable struct _MoveStats
  kind::Symbol
  attempts::Int
  accepted::Int
  changed::Int
  infeasible::Int
  nanoseconds::UInt64
end
_MoveStats(kind) = _MoveStats(kind, 0, 0, 0, 0, 0)

function _count_move!(stats, outcome, changed, start)
  stats.attempts += 1
  stats.accepted += outcome === :accepted
  stats.infeasible += outcome === :infeasible
  stats.changed += changed
  stats.nanoseconds += time_ns() - start
  return nothing
end

"""
    move_diagnostics(fit)

One row per chain and move. `attempts` includes infeasible selections.
`accepted` counts accepted Metropolis proposals and is missing for
Gibbs draws and callbacks. `changed` counts changes to the returned
state, including a conditional redraw of sources after rejection.
Elapsed seconds include the first invocation and any compilation.
"""
function move_diagnostics(fit)
  rows = DataFrame(chain=Int[], move=String[], kind=Symbol[], attempts=Int[],
                   accepted=Union{Int,Missing}[], changed=Int[], infeasible=Int[],
                   seconds=Float64[])
  for (i, mc) in enumerate(fit.markov_chains)
    for name in sort!(collect(keys(mc.stats)))
      s = mc.stats[name]
      accepted = s.kind === :mh ? s.accepted : missing
      push!(rows, (i, name, s.kind, s.attempts, accepted, s.changed,
                   s.infeasible, s.nanoseconds / 1e9))
    end
  end
  return rows
end

"""
A resumable chain. `current` is the most recent completed state.
`draws` and `saved_sweeps` include initialization at sweep zero, then
the selected completed sweeps. `length(chain)` counts all completed sweeps.
"""
mutable struct MarkovChain{S,M<:AbstractILM,D,A}
  current::D
  draws::Vector{D}
  saved_sweeps::Vector{Int}
  iterations::Int
  chain_rng::Union{Nothing,MersenneTwister}
  tuning::A
  stats::Dict{String,_MoveStats}
end

function _chain(::Type{S}, ::Type{M}, state::D, rng, tuning::A; save_initial=true) where {S,M,D,A}
  draws = save_initial ? D[_snapshot(state)] : D[]
  return MarkovChain{S,M,D,A}(state, draws, save_initial ? [0] : Int[], 0, rng, tuning,
                               Dict{String,_MoveStats}())
end

function _snapshot(d::HistoryDraw{P,L,H}) where {P,L,H<:Events}
  return HistoryDraw(copy(getfield(d, :history)), (risk=copy(d.parameters.risk),
                     substitution=d.parameters.substitution), deepcopy(getfield(d, :sources)), d.score)
end

# Install source terms only once the whole sweep has returned. In
# particular, a failed extension must not change the next conditional.
function _advance!(mc::MarkovChain{S}, step::Tuple{HistoryDraw,Any}, save_every) where S<:DiseaseStateSequence
  state, terms = step
  mc.tuning.network_logprobabilities = terms
  return _advance!(mc, state, save_every)
end

function _advance!(mc, state, save_every)
  mc.current = state
  mc.iterations += 1
  if save_every > 0 && mc.iterations % save_every == 0
    push!(mc.draws, _snapshot(state))
    push!(mc.saved_sweeps, mc.iterations)
  end
  return mc
end

# Send just the restart state to a worker. It returns a new chunk of draws.
function _checkpoint(mc::MarkovChain)
  return typeof(mc)(_snapshot(mc.current), similar(mc.draws, 0), Int[], mc.iterations,
                    deepcopy(mc.chain_rng), deepcopy(mc.tuning), deepcopy(mc.stats))
end

function _append_chunk!(mc, chunk)
  mc.current, mc.iterations = chunk.current, chunk.iterations
  mc.chain_rng, mc.tuning, mc.stats = chunk.chain_rng, chunk.tuning, chunk.stats
  append!(mc.draws, chunk.draws)
  append!(mc.saved_sweeps, chunk.saved_sweeps)
  return mc
end

Base.length(mc::MarkovChain) = mc.iterations
function Base.show(io::IO, mc::MarkovChain{S,M}) where {S,M}
  print(io, "$S $M Markov chain (iterations = $(length(mc)))")
end

# Expose the familiar columns without building a second set of draws.
struct _DrawColumn{K,T,V} <: AbstractVector{T}
  draws::V
end
_column(::Type{T}, ::Val{K}, draws::V) where {T,K,V} = _DrawColumn{K,T,V}(draws)
Base.size(x::_DrawColumn) = size(x.draws)
Base.IndexStyle(::Type{<:_DrawColumn}) = IndexLinear()
Base.getindex(x::_DrawColumn{:log_posterior}, i::Int) = sum(x.draws[i].score)
Base.getindex(x::_DrawColumn{:events}, i::Int) = getfield(x.draws[i], :history)
Base.getindex(x::_DrawColumn{:transmission_network}, i::Int) = getfield(x.draws[i], :sources)
Base.getindex(x::_DrawColumn{:risk_parameters}, i::Int) = x.draws[i].parameters.risk
Base.getindex(x::_DrawColumn{:substitution_model}, i::Int) = x.draws[i].parameters.substitution

function Base.getproperty(mc::MarkovChain{S,M}, name::Symbol) where {S,M}
  name === :log_posterior && return _column(Float64, Val(name), getfield(mc, :draws))
  if S <: DiseaseStateSequence
    name === :log_base_posterior && return _marginal(getfield(mc, :current).score)
    name === :events && return _column(Events{S}, Val(name), getfield(mc, :draws))
    name === :risk_parameters && return _column(RiskParameters{S}, Val(name), getfield(mc, :draws))
    if name === :transmission_network
      return M === ILM ? nothing : _column(TransmissionNetwork, Val(name), getfield(mc, :draws))
    elseif name === :substitution_model
      return M === PhyloILM ? _column(NucleicAcidSubstitutionModel, Val(name), getfield(mc, :draws)) : nothing
    end
    name in fieldnames(_CourseTuning) && return getfield(getfield(mc, :tuning), name)
  end
  return getfield(mc, name)
end

function Base.propertynames(mc::MarkovChain{S}, private::Bool=false) where S
  names = (fieldnames(typeof(mc))..., :log_posterior)
  S <: DiseaseStateSequence || return names
  return (names..., :events, :transmission_network, :risk_parameters, :substitution_model,
          :log_base_posterior, fieldnames(_CourseTuning)...)
end

function _course_tuning(terms,sm,needs_replay)
  return _CourseTuning(terms, OnlineStats.CovMatrix(),
                       sm === nothing ? nothing : OnlineStats.CovMatrix(), nothing, nothing, needs_replay)
end

function _course_chain(::Type{M}, e::Events{S}, net, rp, sm, base, terms, prior, genetic) where {S,M}
  needs_replay = prior === nothing || genetic === nothing || (M !== ILM && isempty(terms))
  prior = something(prior, 0.0)
  genetic = something(genetic, 0.0)
  score = HistoryScore(base - prior - genetic, terms === nothing ? 0.0 : sum(terms),
                       0.0, prior, genetic)
  draw = HistoryDraw(e, (risk=rp, substitution=sm), net, score)
  tuning = _course_tuning(terms,sm,needs_replay)
  return _chain(S, M, draw, nothing, tuning)
end

MarkovChain{S,ILM}(e::Events{S}, rp::RiskParameters{S}, base::Float64; prior=nothing) where S =
  _course_chain(ILM, e, nothing, rp, nothing, base, nothing, prior, 0.0)

function MarkovChain{S,TNILM}(e::Events{S}, n::TransmissionNetwork, rp::RiskParameters{S},
                              base::Float64; network_logprobabilities=Float64[], prior=nothing) where S
  return _course_chain(TNILM, e, n, rp, nothing, base, network_logprobabilities, prior, 0.0)
end

function MarkovChain{S,PhyloILM}(e::Events{S}, n::TransmissionNetwork, rp::RiskParameters{S},
                                 sm::NASM, base::Float64; network_logprobabilities=Float64[],
                                 prior=nothing, genetic=nothing) where S
  return _course_chain(PhyloILM, e, n, rp, sm, base, network_logprobabilities, prior, genetic)
end

function TransmissionNetworkDistribution(x::MarkovChain{S}; burnin::Int64=0, thin::Int64=1) where S<:DiseaseStateSequence
  x.transmission_network === nothing &&
    throw(ArgumentError("Use source_probabilities(fit) to reconstruct conventional ILM sources"))
  return TNDistribution(x.transmission_network[1+burnin:thin:end])
end

# A manually constructed chain can supply only the combined density. Recover
# its components before any transition uses the prior, sequence or source terms.
function _ensure_course_score!(mc::MarkovChain{S,M}, fit) where {S,M}
  mc.tuning.needs_replay || return mc.network_logprobabilities
  d = mc.current
  score = replay(fit, d)
  isfinite(sum(score)) || throw(ArgumentError("The starting state has zero posterior support"))
  terms = nothing
  if M !== ILM
    h, p = d.history, d.parameters
    terms = zeros(length(h.initial))
    _source_score(_course_model(fit, h, p), h, p, d.sources, terms)
  end
  mc.current = HistoryDraw(getfield(d, :history), d.parameters, getfield(d, :sources), score)
  mc.tuning.network_logprobabilities = terms
  if !isempty(mc.saved_sweeps) && last(mc.saved_sweeps) == mc.iterations
    mc.draws[end] = _snapshot(mc.current)
  end
  mc.tuning.needs_replay = false
  return terms
end
