"""
    LikelihoodWorkspace(model::EpidemicModel)

Reusable scratch storage for one likelihood stream. Each chain needs its
own workspace. Conventional models never allocate network buffers. The
independent replay uses the state vector and one slot per positive exit.
"""
mutable struct LikelihoodWorkspace{S,A,U}
  states::Vector{Symbol}
  person::Vector{Int}
  edge::Vector{Int}
  rates::Vector{Float64}
  infectious::A
  outcome::Symbol
  updates::U
  profile::Any
  genetics::Union{Nothing,_GeneticCache}
  date_pairs::Union{Nothing,Matrix{Float64}}
end

function _workspace(::Type{S}, states, indices, updates=nothing) where S
  return LikelihoodWorkspace{S,typeof(indices),typeof(updates)}(
    states, Int[], Int[], Float64[], indices, :pending, updates, nothing, nothing, nothing)
end
