using Test, Random, DataFrames, Pathogen, CairoMakie
if !isdefined(@__MODULE__, :QuestionExamples)
  include(joinpath(@__DIR__, "..", "..", "docs", "examples", "questions", "answers.jl"))
end

@testset "Every history contributes to the count distribution" begin
  fit = QuestionExamples.competing_histories()
  result = posterior(fit, InfectionDate(1;episode=2); burnin=0)
  fig = Figure(size=(820,800))
  ax = epidemicplot!(fig[1,1], result; times=0:6)
  layer = only(ax.scene.plots)
  @test layer isa Makie.Heatmap
  @test layer[1][] ≈ [0.,.5,1.5,2.5,3.5,4.5,5.5,6.]
  @test layer[2][] ≈ [-.5,.5,1.5,2.5]
  @test size(layer[3][]) == (7,3)
  @test vec(sum(layer[3][]; dims=2)) ≈ ones(7)
  @test layer[3][][6,:] ≈ [0.,1/3,2/3]
  @test occursin("Each column sums to 100%",ax.subtitle[])
  @test length(filter(x -> x isa Colorbar, fig.content)) == 1

  weights = [.25,.625,.125]
  particles = ParticleFit(fit,sampling_plan(fit,result.question),3,
                          [chain.current for chain in fit.markov_chains], weights,
                          log.(weights), [1,1,2],DataFrame(),0.)
  bins = [0., 2., 4., 6.]
  ax = Axis(fig[2,1]; title="New episodes")
  @test epidemicplot!(ax, particles; quantity=:incidence, times=bins) === ax
  layer = only(ax.scene.plots)
  @test ax.title[] == "New episodes"
  @test layer[1][] ≈ bins
  @test layer[3][] ≈ [0. 0. 1.; .75 .25 0.; .875 .125 0.]
  @test !isempty(Makie.colorbuffer(fig))

  homogeneous = epidemicplot!(Figure()[1,1], fit; times=[0.,.25,.75],burnin=0)
  @test only(homogeneous.scene.plots)[3][] == ones(3,1)
  sparse = epidemicplot!(Figure()[1,1], fit; times=[0.,2.,4.25],burnin=0, style=:interval)
  @test all(p -> !(p isa Makie.Heatmap), sparse.scene.plots)
  @test occursin("pointwise interval",sparse.subtitle[])
  @test_throws ArgumentError epidemicplot(result; style=:unknown)
  @test_throws ArgumentError epidemicplot(result; style=:distribution, examples=1, rng=MersenneTwister(53))
  @test_throws ArgumentError epidemicplot(result; style=:interval, quantity=:peak_time)
  @test_throws ArgumentError epidemicplot(first(particles.draws).history; style=:distribution)
end

@testset "Paired parameters retain weights, bounds and dependence" begin
  fit = QuestionExamples.competing_histories()
  a, b = ParameterValue(:outside;units="per day"), ClockRate()
  x, y = posterior(fit,a;burnin=0), posterior(fit,b;burnin=0)
  fig = Figure(size=(800,450))
  view = posteriorplot!(fig[1,1],x,y; bins=3, axis=(ylabel="Clock",))
  @test view.axis.xlabel[] == "outside (per day)"
  @test view.axis.ylabel[] == "Clock"
  @test occursin("Illustrative",view.axis.subtitle[])
  @test view.series.xedges ≈ collect(range(.5,1.5;length=4))
  @test view.series.yedges ≈ collect(range(.2,.4;length=4))
  @test view.series.probabilities ≈ [1 0 0;0 1 0;0 0 1] ./ 3
  @test view.layers.marks[3][] ≈ view.series.probabilities
  @test !isempty(Makie.colorbuffer(fig))

  weights = [.25,.625,.125]
  particles = ParticleFit(fit,sampling_plan(fit,a),3,
                          [chain.current for chain in fit.markov_chains], weights,
                          log.(weights), [1,1,2],DataFrame(),0.)
  px, py = posterior(particles,a), posterior(particles,b)
  ax = Axis(Figure()[1,1])
  weighted = posteriorplot!(ax, px,py; bins=3)
  @test weighted.axis === ax
  @test weighted.series.probabilities ≈ [.25 0 0; 0 .625 0; 0 0 .125]
  @test posteriorplot(px,py) isa Figure
  @test_throws ArgumentError posteriorplot(x,py)
  @test_throws ArgumentError posteriorplot(x,posterior(fit,InfectionDate(1);burnin=0))
  @test_throws ArgumentError posteriorplot(x,y;bins=0)
  @test_throws ArgumentError posteriorplot(x,y;bins=1.5)
end

@testset "A rounded upper colour limit keeps its percentage label" begin
  ext = Base.get_extension(Pathogen,:PathogenMakieExt)
  fig = Figure()
  ext._probability_map!(fig[1,1], 0:5, 0:5, fill(0.04,5,5); label="Probability")
  bar = only(filter(x -> x isa Colorbar, fig.content))
  @test last(bar.axis.tickvalues[]) == 0.04f0
  @test last(bar.axis.ticklabels[]) == "4%"
end
