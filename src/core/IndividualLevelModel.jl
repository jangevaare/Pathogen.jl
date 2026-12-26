"""Common supertype for individual-level models."""
abstract type AbstractILM end

"""
Conventional continuous-time individual-level model. Fit the total
acquisition hazard without retaining a transmission network. For the
discrete-time framework see [Deardon et al. (2010)](https://www3.stat.sinica.edu.tw/statistica/j20n1/J20N18/J20N18.html).
With [`SourceRates`](@ref), recover source probabilities after fitting.
"""
struct ILM <: AbstractILM end

"""
Transmission network model, retaining the source of each acquisition.
[Angevaare, Feng and Deardon (2021)](https://doi.org/10.1016/j.sste.2021.100410)
describe the competing risks of transmission and their
[2022 software paper](https://doi.org/10.18637/jss.v104.i04) describes
the original Pathogen.jl implementation.
"""
struct TNILM <: AbstractILM end

"""
Transmission network model with dated sequence evidence. The history
and its links determine the genealogy used to score the sequences.
See [Angevaare (2020, §4.2.3)](https://hdl.handle.net/10214/21323) and
[`GeneticData`](@ref) for the choice of root.
"""
struct PhyloILM <: AbstractILM end

"""Long name for [`TNILM`](@ref), which retains episode links."""
const TransmissionNetworkILM = TNILM
"""Long name for [`PhyloILM`](@ref), which also uses dated sequence evidence."""
const PhylodynamicILM = PhyloILM
const _NonSequenceILM = Union{TNILM,ILM}
