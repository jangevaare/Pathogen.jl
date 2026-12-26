"""
    EpidemicState(history, transmissions, parameters)
    EpidemicState(history; transmissions=nothing, parameters=NamedTuple())

One proposed explanation of an outbreak. A transmission identifies two
episodes, or an outside origin. A marginal ILM stores `nothing` for the
whole set of transmissions. Observations, derived trees, likelihoods and
sampler settings live outside the state. Use [`replay`](@ref) to check it.
"""
struct EpidemicState{H,Z,P}
  history::H
  transmissions::Z
  parameters::P
end
EpidemicState(h::History; transmissions=nothing, parameters=NamedTuple()) =
  EpidemicState(h, transmissions, parameters)

# An Events value stores exactly one date per possible transition. Public
# access always presents histories and episode links. The one-pass kernels
# and column summaries can read the same dates without materializing a copy.
_stored_history(s::EpidemicState) = getfield(s, :history)
_stored_links(s::EpidemicState) = getfield(s, :transmissions)

# Reuse the history already sorted for replay when converting a person
# network to episode links.
_state_links(s::EpidemicState, h) = _stored_links(s)
function _state_links(s::EpidemicState{<:Events}, h)
  net = _stored_links(s)
  return net === nothing ? nothing : _episode_links(h, net)
end

function Base.getproperty(s::EpidemicState{<:Events}, key::Symbol)
  key === :history && return History(_stored_history(s))
  if key === :transmissions && _stored_links(s) !== nothing
    return _state_links(s, s.history)
  end
  return getfield(s, key)
end
