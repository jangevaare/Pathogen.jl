"""Common supertype for individual-level models."""
abstract type AbstractILM end

"""Conventional continuous-time model, integrating over who infected whom."""
struct ILM <: AbstractILM end

"""Transmission network model, retaining the source of each acquisition."""
struct TNILM <: AbstractILM end

"""Transmission network model with dated sequence evidence."""
struct PhyloILM <: AbstractILM end

"""Long name for [`TNILM`](@ref), which retains episode links."""
const TransmissionNetworkILM = TNILM
"""Long name for [`PhyloILM`](@ref), which also uses dated sequence evidence."""
const PhylodynamicILM = PhyloILM
const _NonSequenceILM = Union{TNILM,ILM}
