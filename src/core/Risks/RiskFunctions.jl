"""
    RiskFunctions{SI}(sparks, susceptibility, infectivity, transmissibility)
    RiskFunctions{SIR}(sparks, susceptibility, infectivity, transmissibility, removal)
    RiskFunctions{SEI}(sparks, susceptibility, infectivity, transmissibility, latency)
    RiskFunctions{SEIR}(sparks, susceptibility, infectivity, transmissibility, latency, removal)

Define the rates for a one-pass disease course. Each function receives
its own [`RiskParameters`](@ref) group, the population and an individual.
Only `infectivity` takes two individuals, recipient `i` then source `j`.

For each susceptible `i`, add the external rate `sparks` to the sum over
infectious `j` of the following products.

```julia
susceptibility(p.susceptibility, pop, i) *
    infectivity(p.infectivity, pop, i, j) *
    transmissibility(p.transmissibility, pop, j)
```

`latency` is the rate of leaving the exposed state and `removal` the rate
of leaving the infectious state. Supply rates per time unit. For example,
a constant removal rate of 0.25 per day gives a mean duration of four days.
"""
struct RiskFunctions{T <: DiseaseStateSequence, A, B, C, D, E, F}
  sparks::A
  susceptibility::B
  infectivity::C
  transmissibility::D
  latency::E
  removal::F
end

RiskFunctions{SEIR}(ϵ, Ωs, κ, Ωt, Ωl, Ωr) =
  RiskFunctions{SEIR, typeof(ϵ), typeof(Ωs), typeof(κ), typeof(Ωt), typeof(Ωl), typeof(Ωr)}(ϵ, Ωs, κ, Ωt, Ωl, Ωr)

RiskFunctions{SEI}(ϵ, Ωs, κ, Ωt, Ωl) =
  RiskFunctions{SEI, typeof(ϵ), typeof(Ωs), typeof(κ), typeof(Ωt), typeof(Ωl), Nothing}(ϵ, Ωs, κ, Ωt, Ωl, nothing)

RiskFunctions{SIR}(ϵ, Ωs, κ, Ωt, Ωr) =
  RiskFunctions{SIR, typeof(ϵ), typeof(Ωs), typeof(κ), typeof(Ωt), Nothing, typeof(Ωr)}(ϵ, Ωs, κ, Ωt, nothing, Ωr)

RiskFunctions{SI}(ϵ, Ωs, κ, Ωt) =
  RiskFunctions{SI, typeof(ϵ), typeof(Ωs), typeof(κ), typeof(Ωt), Nothing, Nothing}(ϵ, Ωs, κ, Ωt, nothing, nothing)

function Base.show(io::IO, x::RiskFunctions{T}) where T <: DiseaseStateSequence
  return print(io, "$T model risk functions")
end
