"""
Common supertype for the one-pass course names `SI`, `SIR`, `SEI` and `SEIR`.
Supply a name to [`DiseaseGraph`](@ref) to build the corresponding graph.
A custom course needs its own states and transitions, with no new subtype.
"""
abstract type DiseaseStateSequence end
"""
One-pass susceptible → exposed → infectious → removed course.
Acquisition (`:exposure`) precedes the start of infectiousness (`:infection`).
"""
abstract type SEIR <: DiseaseStateSequence end
"""One-pass susceptible → infectious → removed course with acquisition at `:infection`."""
abstract type SIR <: DiseaseStateSequence end
"""One-pass susceptible → exposed → infectious course with acquisition at `:exposure`."""
abstract type SEI <: DiseaseStateSequence end
"""One-pass susceptible → infectious course. Infection lasts through follow-up."""
abstract type SI <: DiseaseStateSequence end
