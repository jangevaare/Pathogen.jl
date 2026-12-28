using Test, Random, Pathogen, CairoMakie, Distributions, DataFrames

if !isdefined(@__MODULE__,:QuestionExamples)
  include(joinpath(@__DIR__,"..","..","docs","examples","questions","answers.jl"))
end

@testset "A standalone figure and a composable panel for each scientific question" begin
  fit = QuestionExamples.competing_histories()
  reference = QuestionExamples.questions()
  @test length(reference) == 12
  mktempdir() do directory
    for (index,(question,estimate,occurrence)) in enumerate(reference)
      result = posterior(fit,question;burnin=0)
      @test summary(result).estimate ≈ estimate
      @test summary(result).occurrence ≈ occurrence
      panel = Figure(size=(720,420))
      handles = posteriorplot!(panel[1,1],result)
      @test handles.axis isa Axis
      @test handles.answer.conditioning == result.conditioning
      @test handles.series === result.distribution
      @test sum(handles.series.probabilities .* handles.series.values) ≈ estimate
      @test replace(handles.axis.title[], "\n"=>" ") == result.label
      @test occursin(string(result.estimator),handles.axis.subtitle[])
      if occurrence < 1
        @test occursin("66.7%",handles.axis.subtitle[])
      end
      standalone = Makie.plot(result)
      @test standalone isa Figure
      for (suffix,figure) in (("svg",standalone),("png",panel))
        path = joinpath(directory,"question-$index.$suffix")
        save(path,figure)
        @test filesize(path) > 500
      end
    end
  end
end

@testset "Absent episodes, mean-only answers, mixtures and custom units" begin
  fit = QuestionExamples.two_introductions()
  figures = Figure(size=(1350,880))
  count = posterior(fit,IntroductionCount();burnin=0)
  panel = posteriorplot!(figures[1,1],count)
  @test panel.series.values == [0.,1.,2.]
  @test panel.series.probabilities ≈ [0.25,0.50,0.25]
  absent = posterior(fit,InfectionDate(2;episode=2);burnin=0)
  empty = posteriorplot!(figures[1,2],absent)
  @test empty.series.kind === :empty && isempty(empty.series.values)
  average = posterior(fit,ReproductionNumber();burnin=0)
  mean_panel = posteriorplot!(figures[2,1],average)
  @test mean_panel.series.kind === :mean_only && isempty(mean_panel.series.values)
  custom = CustomQuestion("How many state changes occurred during follow-up?",
                          draw -> length(draw.state.history);outcome=:count,units="changes")
  axis = Axis(figures[2,2])
  custom_panel = posteriorplot!(axis,posterior(fit,custom;burnin=0);wrap=30)
  @test custom_panel.axis === axis
  @test axis.xlabel[] == "Changes"
  @test occursin("\n",axis.title[])
  @test !isempty(Makie.colorbuffer(figures))
end

@testset "Dates, parameter scales and Monte Carlo precision" begin
  fit = QuestionExamples.competing_histories()
  date = posterior(fit,InfectionDate(1;episode=2);burnin=0)
  examples = realizations(MersenneTwister(54),fit,date;n=2,given=:defined)
  clock = posterior(fit,ClockRate();burnin=0)
  fig = Figure(size=(1450,870))
  panel = posteriorplot!(fig[1,1],date;examples,report_window=(3.8,4.8))
  @test panel.series.cdf ≈ [0.5,1.]
  @test occursin("No such episode 33.3%",replace(panel.axis.subtitle[], "\n"=>" "))
  parameter = posteriorplot!(fig[1,2],clock;prior=Gamma(2.,0.15),logscale=true)
  @test parameter.axis.xscale[] === log10
  precision = precisionplot!(fig[2,1],date)
  @test precision.series === date.draws
  @test isequal(precision.series.value,[4.,missing,4.5])
  @test precisionplot(clock) isa Figure
  @test_throws ArgumentError posteriorplot(clock;examples)
  @test_throws ArgumentError posteriorplot(date;prior=Gamma(1,1))
  weights = [0.2,0.4,0.4]
  particles = ParticleFit(fit,sampling_plan(fit,date.question),3,
                          [chain.current for chain in fit.markov_chains],weights,
                          log.(weights),[1,2,1],DataFrame(),0.)
  particle_result = posterior(particles,date.question)
  concentration = precisionplot!(fig[2,2],particle_result)
  @test concentration.series.weight ≈ weights
  @test occursin("lineages",concentration.axis.subtitle[])
  @test !occursin("R-hat",concentration.axis.subtitle[])
  @test !isempty(Makie.colorbuffer(fig))
end

@testset "Compare people, times and sources only on compatible denominators" begin
  fit = QuestionExamples.competing_histories()
  read_answer(question) = posterior(fit,question;burnin=0)
  incidence = [read_answer(EverInfected(i)) for i in 1:2]
  status = [read_answer(InfectiousAt(1,t)) for t in (5.,0.,3.)]
  sources = [read_answer(InfectedBy(1,j;episode=2,estimator=:draw)) for j in (0,2)]
  fig = Figure(size=(730,1150))
  @test posteriorplot!(fig[1,1],incidence).series.probabilities == [1.,1.]
  curve = posteriorplot!(fig[2,1],status;visits=[5. => false])
  @test !isnothing(curve.layers.observations[2])
  @test_throws ArgumentError posteriorplot(incidence;visits=[5. => true])
  @test curve.series.x == [0.,3.,5.]
  @test curve.series.probabilities ≈ [0.,0.,2/3]
  @test posteriorplot!(fig[3,1],sources).series.probabilities ≈ [0.5,0.5]
  @test_throws ArgumentError posteriorplot([sources;read_answer(InfectedBy(1,2))])
  # The same study and thinning settings can describe different samples
  # if a chain continued between the two calls to posterior.
  iterate!(fit, 1)
  @test_throws ArgumentError posteriorplot([first(incidence), read_answer(EverInfected(2))])
  @test !isempty(Makie.colorbuffer(fig))
end
