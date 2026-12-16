# This suite uses the separate benchmark project on modern Julia.
using Test
include("slice_ext.jl")
include("diagnostics_ext.jl")
include("abstract_ext.jl")
for name in ("test_sir_density", "test_nuts", "test_continuous", "test_field", "test_timing",
             "test_history_summary", "test_dispersed", "test_guided", "test_graft")
    include(joinpath(@__DIR__, "..", "benchmark", "mixing", name * ".jl"))
end
