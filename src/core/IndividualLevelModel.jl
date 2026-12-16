abstract type IndividualLevelModel end
const ILM = IndividualLevelModel

abstract type TransmissionNetworkILM <: ILM end
const TNILM = TransmissionNetworkILM

abstract type PhylodynamicILM <: ILM end
const PhyloILM = PhylodynamicILM

"""
    ContinuousTimeILM

Select the continuous-time likelihood with transmission sources integrated
out. The existing `ILM` name remains the abstract model family.
"""
abstract type ContinuousTimeILM <: ILM end
const _NonSequenceILM = Union{TNILM,ContinuousTimeILM}
