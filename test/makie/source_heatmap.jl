using Test, Pathogen, CairoMakie, DataFrames

if !isdefined(@__MODULE__, :QuestionExamples)
  include(joinpath(@__DIR__,"..","..","docs","examples","questions","answers.jl"))
end

@testset "Source probabilities conditional on acquisition time" begin
  fit = QuestionExamples.competing_histories()
  read_answer(q) = posterior(fit,q;burnin=0)
  acquisition = read_answer(InfectionDate(1;episode=2))
  q = InfectedBy(1,2;episode=2,estimator=:draw)
  parent = read_answer(q)
  outside = read_answer(InfectedBy(1,0;episode=2,estimator=:draw))
  fig = Figure(size=(760,580))

  # Of the three histories, one has no second episode, one has B at
  # exactly 4 and the last has an external introduction at 4.5.
  a = posteriorplot!(fig[1,1],[parent]; acquisition, cutpoints=[3.5,4.0])
  @test a.layers.marks isa Makie.Heatmap
  @test Tuple(a.layers.marks.colorrange[]) == (0.,1.)
  @test a.series.kind === :sources_by_date
  @test a.series.labels == ["B","Other sources"]
  @test exp.(a.series.logmass) ≈ [0.,0.5,0.5]
  @test all(isnan,a.series.probabilities[1,:])
  @test a.series.probabilities[2:end,:] ≈ [1. 0.; 0. 1.; 0.5 0.5]
  @test occursin("66.7%",a.axis.subtitle[])
  @test occursin("illustrative histories",a.axis.subtitle[])
  @test last(a.axis.xticks[][2]) == "All dates\n100%"

  b = posteriorplot!(fig[2,1],[outside,parent]; acquisition,cutpoints=[4.])
  @test sort(b.series.labels) == ["B","Outside"]
  @test b.series.probabilities[:,only(findall(==("B"),b.series.labels))] ≈ [1.,0.,0.5]
  @test b.series.probabilities[end,:] ≈ [summary(outside).estimate,summary(parent).estimate]
  @test !isempty(Makie.colorbuffer(fig))
  @test posteriorplot([parent];acquisition,cutpoints=3:4) isa Figure
  @test_throws ArgumentError posteriorplot([parent];acquisition)
  @test_throws ArgumentError posteriorplot([parent];cutpoints=[4.])
  @test_throws ArgumentError posteriorplot([acquisition];acquisition,cutpoints=[4.])
  @test_throws ArgumentError posteriorplot([parent];acquisition,cutpoints=[4.],visits=[])
  @test_throws ArgumentError posteriorplot([parent,parent];acquisition,cutpoints=[4.])
  for bad in ([],[4.,3.],[4.,4.],[-1.],[NaN],[Inf],[6.])
    @test_throws ArgumentError posteriorplot([parent];acquisition,cutpoints=bad)
  end
  for mismatch in (read_answer(InfectionDate(1)), read_answer(InfectionDate(2)),
                   posterior(QuestionExamples.competing_histories(),acquisition.question;burnin=0))
    @test_throws ArgumentError posteriorplot([parent];acquisition=mismatch,cutpoints=[4.])
  end
  iterate!(fit,1)
  @test_throws ArgumentError posteriorplot([read_answer(q)];acquisition,cutpoints=[4.])
end

@testset "Averaged source shares and rare acquisition intervals" begin
  fit = QuestionExamples.two_introductions()
  acquisition = posterior(fit,InfectionDate(2);burnin=0)
  source = posterior(fit,InfectedBy(2,1;estimator=:conditional);burnin=0)
  ax = Axis(Figure()[1,1];title="One acquisition")
  panel = posteriorplot!(ax,[source];acquisition,cutpoints=[1.])
  @test panel.axis.title[] == "One acquisition"
  @test panel.series.probabilities[1,:] == [0.5,0.5]
  @test all(isnan,panel.series.probabilities[2,:])

  fit = QuestionExamples.competing_histories()
  q = InfectedBy(1,2;episode=2,estimator=:draw)
  particles = ParticleFit(fit,sampling_plan(fit,q),3,
    [chain.current for chain in fit.markov_chains],[0.,0.,1.],[-800.,-Inf,0.],
    [1,2,1],DataFrame(),0.)
  dates = posterior(particles,InfectionDate(1;episode=2))
  panel = posteriorplot!(Figure()[1,1],[posterior(particles,q)];acquisition=dates,cutpoints=[4.])
  @test panel.series.logmass[1] ≈ -800
  @test panel.series.probabilities[1,:] == [1.,0.]
  @test panel.series.probabilities[2,:] == [0.,1.]
  @test occursin("<0.1%",first(panel.axis.xticks[][2]))
  @test panel.series.positive[:,1] == [true,false,true]
  @test panel.layers.annotations.text[][3] == "<0.1%"

  # Hiding B must not turn the same rare link into a reported zero.
  outside = InfectedBy(1,0;episode=2,estimator=:draw)
  panel = posteriorplot!(Figure()[1,1],[posterior(particles,outside)];acquisition=dates,
                          cutpoints=[3.5])
  @test panel.series.labels == ["Outside","Other sources"]
  @test panel.series.positive[:,end] == [false,true,true]
  @test panel.layers.annotations.text[][5:6] == ["<0.1%","<0.1%"]
  # Here the small mass is representable but 1 minus that mass rounds to 1.
  rare = exp(-50.)
  particles = ParticleFit(fit,sampling_plan(fit,q),3,
    [chain.current for chain in fit.markov_chains],[rare,0.,1.],[-50.,-Inf,0.],
    [1,2,1],DataFrame(),0.)
  dates = posterior(particles,InfectionDate(1;episode=2))
  panel = posteriorplot!(Figure()[1,1],[posterior(particles,outside)];acquisition=dates,
                          cutpoints=[3.5])
  @test panel.series.probabilities[2:end,end] ≈ [rare,rare]

  # Both supported dates are in the second interval. The particle with
  # no episode carries 40% of the mass and must be omitted throughout.
  weights = [0.2,0.4,0.4]
  particles = ParticleFit(fit,sampling_plan(fit,q),3,
    [chain.current for chain in fit.markov_chains],weights,log.(weights),
    [1,2,1],DataFrame(),0.)
  dates = posterior(particles,InfectionDate(1;episode=2))
  panel = posteriorplot!(Figure()[1,1],[posterior(particles,q)];acquisition=dates,
                          cutpoints=[3.5],color=:black)
  @test panel.series.probabilities[2,:] ≈ [1/3,2/3]
  @test panel.series.probabilities[end,:] ≈ [1/3,2/3]
  @test iszero(first(exp.(panel.series.logmass)))
  @test exp(last(panel.series.logmass)) ≈ 1.
end
