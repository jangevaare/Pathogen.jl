"""
    EpisodeID(individual, id)

An episode is identified by a person and the occurrence ID of its
acquisition. ID zero denotes an episode already present at the start.
"""
struct EpisodeID
  individual::Int
  id::Int
end

"""One directed link to a child episode. `nothing` denotes external pressure."""
struct Transmission
  child::EpisodeID
  source::Union{Nothing,EpisodeID}
end

# Constructors for one-pass person networks. The person alone identifies a
# case in this view. Convert back using the dates to recover the episode IDs.
"""
    ExogenousTransmission(i)

An external acquisition by recipient `i` in a one-pass network.
The convenience constructor uses person `i` as the event ID. For a
dated history use `Transmission(child, nothing)` with the actual
child [`EpisodeID`](@ref).
"""
ExogenousTransmission(i::Integer) = Transmission(EpisodeID(i, i), nothing)

"""
    EndogenousTransmission(i, j)

Transmission from source `j` to recipient `i` in a one-pass network.
This uses person numbers as event IDs. For a dated history use
`Transmission(child, parent)` with the actual episode IDs.
"""
EndogenousTransmission(i::Integer, j::Integer) = Transmission(EpisodeID(i, i), EpisodeID(j, j))
