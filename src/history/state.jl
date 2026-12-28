"""
    EpidemicState(history, transmissions, parameters)
    EpidemicState(history; transmissions=nothing, parameters=NamedTuple())

One proposed explanation of an outbreak. A transmission identifies two
episodes, or an outside origin. A marginal ILM stores `nothing` for the
whole set of transmissions. Observations, derived trees, likelihoods and
sampler settings live outside the state. Use [`logtarget`](@ref) to check it.
"""
struct EpidemicState{H,Z,P}
  history::H
  transmissions::Z
  parameters::P
end
EpidemicState(h::History; transmissions=nothing, parameters=NamedTuple()) =
  EpidemicState(h, transmissions, parameters)
_stored_history(s::EpidemicState) = getfield(s, :history)
_stored_links(s::EpidemicState) = getfield(s, :transmissions)
