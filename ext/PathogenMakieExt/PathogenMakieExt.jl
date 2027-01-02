module PathogenMakieExt

using Pathogen, Makie, Statistics, DataFrames
import Pathogen
include("common.jl")
include("questions.jl")
include("source_heatmap.jl")
include("probabilities.jl")
include("histories.jl")
include("states.jl")
include("networks.jl")
include("diagnostics.jl")
include("explorer.jl")

end
