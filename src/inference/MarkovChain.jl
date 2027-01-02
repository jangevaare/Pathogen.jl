mutable struct _MoveStats
  kind::Symbol
  attempts::Int
  accepted::Int
  changed::Int
  infeasible::Int
  nanoseconds::UInt64
  # Only accumulate IDs for a fixed event roster. In a recurrent study
  # the same person may have different events in the next draw.
  attempted_dates::Union{Nothing,Set{Int}}
  # For a joint update the linear rates can change even if the
  # random walk for a separate coefficient input was rejected.
  walk_attempts::Int
  walk_accepted::Int
end
_MoveStats(kind) = _MoveStats(kind, 0, 0, 0, 0, 0, nothing, 0, 0)

function _count_move!(stats, outcome, changed, start)
  stats.attempts += 1
  stats.accepted += outcome === :accepted
  stats.infeasible += outcome === :infeasible
  stats.changed += changed
  stats.nanoseconds += time_ns() - start
  return nothing
end

"""
    move_diagnostics(fit; include_walks=false)

One row per chain and move. `attempts` includes infeasible selections.
`accepted` counts accepted Metropolis proposals and is missing for
Gibbs draws and callbacks. `changed` counts changes to the returned
state, including a conditional redraw of sources after rejection.
Elapsed seconds include the first invocation and any compilation.

Set `include_walks=true` for the Gaussian proposal counts within a
[`RateAllocation`](@ref) with one extra input. The columns `walk_attempts`
and `walk_accepted` exclude independent prior proposals and conditional
draws of the linear rates. Other updates have zero counts in both columns.
"""
function move_diagnostics(fit; include_walks::Bool=false)
  rows = DataFrame(chain=Int[], move=String[], kind=Symbol[], attempts=Int[],
                   accepted=Union{Int,Missing}[], changed=Int[], infeasible=Int[],
                   seconds=Float64[])
  if include_walks
    rows.walk_attempts = Int[]
    rows.walk_accepted = Int[]
  end
  for (i, mc) in enumerate(fit.markov_chains)
    for name in sort!(collect(keys(mc.stats)))
      s = mc.stats[name]
      accepted = s.kind === :mh ? s.accepted : missing
      row = (i, name, s.kind, s.attempts, accepted, s.changed,
             s.infeasible, s.nanoseconds / 1e9)
      push!(rows, include_walks ? (row..., s.walk_attempts, s.walk_accepted) : row)
    end
  end
  return rows
end

"""
A resumable chain. `current` is the most recent completed state.
`draws` and `saved_sweeps` include initialization at sweep zero, then
the selected completed sweeps. `length(chain)` counts all completed sweeps.
"""
mutable struct MarkovChain{M<:AbstractILM,D,A}
  current::D
  draws::Vector{D}
  saved_sweeps::Vector{Int}
  iterations::Int
  chain_rng::Union{Nothing,MersenneTwister}
  tuning::A
  stats::Dict{String,_MoveStats}
  analysis_id::UInt128
  adaptation_until::Int
  adaptation_interval::Int
  adaptation_regularization::Float64
end

function _chain(::Type{M}, state::D, rng, tuning::A;
                save_initial=true, analysis_id=zero(UInt128)) where {M,D,A}
  draws = save_initial ? D[_snapshot(state)] : D[]
  return MarkovChain{M,D,A}(state, draws, save_initial ? [0] : Int[], 0, rng, tuning,
                               Dict{String,_MoveStats}(), analysis_id, 0, 100, 1.e-6)
end

# Agreement at the current draw does not imply identical support or
# density elsewhere. A new analysis must import a state explicitly.
function _check_continuation(mc,problem)
  mc.analysis_id == problem.analysis_id ||
    throw(ArgumentError("Use the fit that started this chain or start!(fit, chain.current.state) for a new analysis"))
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
                    deepcopy(mc.chain_rng), deepcopy(mc.tuning), deepcopy(mc.stats), mc.analysis_id,
                    mc.adaptation_until, mc.adaptation_interval, mc.adaptation_regularization)
end

function _append_chunk!(mc, chunk)
  mc.current, mc.iterations = chunk.current, chunk.iterations
  mc.adaptation_until = chunk.adaptation_until
  mc.adaptation_interval = chunk.adaptation_interval
  mc.adaptation_regularization = chunk.adaptation_regularization
  mc.chain_rng, mc.tuning, mc.stats = chunk.chain_rng, chunk.tuning, chunk.stats
  append!(mc.draws, chunk.draws)
  append!(mc.saved_sweeps, chunk.saved_sweeps)
  return mc
end

Base.length(mc::MarkovChain) = mc.iterations
function Base.show(io::IO, mc::MarkovChain{M}) where M
  print(io, "$M Markov chain (iterations = $(length(mc)))")
end

# Expose the familiar columns without building a second set of draws.
struct _DrawColumn{K,T,V} <: AbstractVector{T}
  draws::V
end
_column(::Type{T}, ::Val{K}, draws::V) where {T,K,V} = _DrawColumn{K,T,V}(draws)
Base.size(x::_DrawColumn) = size(x.draws)
Base.IndexStyle(::Type{<:_DrawColumn}) = IndexLinear()
Base.getindex(x::_DrawColumn{:log_posterior}, i::Int) = sum(x.draws[i].score)

function Base.getproperty(mc::MarkovChain, name::Symbol)
  name === :log_posterior && return _column(Float64, Val(name), getfield(mc, :draws))
  return getfield(mc, name)
end

Base.propertynames(mc::MarkovChain, private::Bool=false) =
  (fieldnames(typeof(mc))..., :log_posterior)
