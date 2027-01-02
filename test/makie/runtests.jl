using Test
if get(ENV, "PATHOGEN_IMPORT_ORDER", "core") == "core"
  using Pathogen
  @test isnothing(Base.get_extension(Pathogen, :PathogenMakieExt))
  using CairoMakie
else
  using CairoMakie
  using Pathogen
end
@test !isnothing(Base.get_extension(Pathogen, :PathogenMakieExt))
CairoMakie.activate!(type="png")
@testset "Figures and linked histories" begin
  for file in ("questions.jl", "source_heatmap.jl", "probabilities.jl", "histories.jl", "diagnostics.jl", "explorer.jl", "reference_images.jl")
    @info "Checking figures" file
    @testset "$file" begin
      include(file)
    end
  end
end
