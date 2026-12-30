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
  @test startswith(panel.axis.subtitle[], "Study 0 to 3 ")
  @test occursin("Median 1 ·", panel.axis.subtitle[])
  @test occursin("credible interval [0, 2]", panel.axis.subtitle[])
  grouped = posteriorplot!(Figure()[1,1],count;group_from=1)
  @test grouped.axis.xticks[] == ([0,1],["0","≥1"])
  @test last.(grouped.layers.marks[1][]) ≈ [0.25,0.75]
  @test grouped.series.probabilities ≈ [0.25,0.50,0.25]
  @test last.(panel.layers.marks[1][]) ≈ [0.25,0.50,0.25]
  for invalid in (0,-1,1.5,true)
    @test_throws ArgumentError posteriorplot!(grouped.axis,count;group_from=invalid)
  end
  @test_throws ArgumentError posterior(fit,InfectionDate(2;episode=2);burnin=0)
  absent = posterior(QuestionExamples.competing_histories(),InfectionDate(1;episode=3);burnin=0)
  empty = posteriorplot!(figures[1,2],absent)
  @test empty.series.kind === :empty && isempty(empty.series.values)
  average = posterior(fit,ReproductionNumber();burnin=0)
  @test average.distribution.values == [0.0,0.5]
  @test_throws ArgumentError posteriorplot!(grouped.axis,average;group_from=2)
  @test average.distribution.probabilities ≈ [0.5,0.5]
  @test summary(average).estimate ≈ 0.25
  @test posteriorplot!(Figure()[1,1],average).layers.marks isa Makie.BarPlot
  mean_only = posterior(fit,ReproductionNumber();burnin=0,distribution=false)
  mean_panel = posteriorplot!(figures[2,1],mean_only)
  @test mean_panel.series.kind === :mean_only && isempty(mean_panel.series.values)
  custom = CustomQuestion("How many state changes occurred during follow-up?",
                          draw -> length(draw.state.history);outcome=:count,units="changes")
  axis = Axis(figures[2,2])
  custom_result = posterior(QuestionExamples.competing_histories(),custom;burnin=0)
  custom_panel = posteriorplot!(axis,custom_result;wrap=30)
  @test custom_panel.axis === axis
  @test axis.xlabel[] == "Changes"
  @test occursin("\n",axis.title[])
  @test !isempty(Makie.colorbuffer(figures))
end

@testset "A dispersed count leaves room for the prior" begin
  ext = Base.get_extension(Pathogen,:PathogenMakieExt)
  dist = (values=0.:9., probabilities=fill(0.1,10))
  data = (distribution=dist, units="people", outcome=:count)
  f = Figure()
  plain, overlaid = Axis(f[1,1]), Axis(f[1,2])
  ext.mass_panel!(plain,data,:blue,nothing)
  ext.mass_panel!(overlaid,data,:blue,Binomial(9,0.5))
  @test !isempty(Makie.colorbuffer(f))
  @test 0.1 < last(plain.finallimits[].widths) < 0.2
  @test maximum(pdf.(Binomial(9,0.5),dist.values)) < last(overlaid.finallimits[].widths) < 0.4
  @test plain.ytickformat[]([0.1]) == ["10.0%"]
end

@testset "Dates, parameter scales and Monte Carlo precision" begin
  fit = QuestionExamples.competing_histories()
  date = posterior(fit,InfectionDate(1;episode=2);burnin=0)
  examples = realizations(MersenneTwister(54),fit,date;n=2,given=:defined)
  clock = posterior(fit,ClockRate();burnin=0)
  fig = Figure(size=(1450,870))
  panel = posteriorplot!(fig[1,1],date;examples,report_window=(3.8,4.8),axis=(xlabel="Day",))
  @test panel.axis.xlabel[] == "Day"
  certain = posterior(fit,InfectionDate(1);burnin=0)
  @test !occursin("No such episode",posteriorplot!(Figure()[1,1],certain).axis.subtitle[])
  @test panel.series.cdf ≈ [0.5,1.]
  @test panel.series.probabilities ≈ [0.5,0.5]
  @test panel.layers.marks isa Makie.BarPlot
  peak = outbreak_distribution(date,:peak)
  @test posteriorplot!(Figure()[1,1],peak).layers.marks isa Makie.Text
  @test occursin("No such episode 33.3%",replace(panel.axis.subtitle[], "\n"=>" "))
  parameter = posteriorplot!(fig[1,2],clock;prior=Gamma(2.,0.15),logscale=true,
                             axis=(xlabel="Clock rate",ylabel="Cumulative probability"))
  @test parameter.axis.xlabel[] == "Clock rate"
  @test parameter.axis.ylabel[] == "Cumulative probability"
  @test parameter.axis.xscale[] === log10
  precision = precisionplot!(fig[2,1],date)
  @test precision.series === date.draws
  @test occursin("illustrative histories",precision.axis.subtitle[])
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
  @test_throws ArgumentError precisionplot(particle_result;running=true)
  @test concentration.series.weight ≈ weights
  @test concentration.series.conditional_weight ≈ [1/3,0,2/3]
  @test concentration.answer.effective_lineages ≈ 1
  @test concentration.axis.xticks[][2] == ["1\nfrom 1","2\nfrom 2","3\nfrom 1"]
  @test last.(concentration.layers.marks[1][]) ≈ [1/3,0,2/3]
  @test occursin("lineages",concentration.axis.subtitle[])
  @test !occursin("R-hat",concentration.axis.subtitle[])
  # Repeated particles share one lineage for the two defined histories.
  pool = repeat(weights,20) ./ 20
  batch = ParticleFit(fit,sampling_plan(fit,date.question),60,
                      repeat(particles.draws,20),pool,log.(pool),repeat([1,2,1],20),DataFrame(),0.)
  result = posterior(batch,date.question)
  before = copy(result.draws)
  curves = precisionplot!(Figure()[1,1],result;legend=false)
  particle = last.(curves.layers.marks[1][])
  lineage = last.(curves.layers.lineages[1][])
  @test particle[[1,21,41,61]] ≈ [0.,2/3,1.,1.]
  @test lineage[1:3] ≈ [0.,1.,1.]
  @test curves.answer.effective_lineages ≈ 1
  @test isequal(result.draws,before)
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
  @test curve.layers.marks isa Makie.Scatter
  @test curve.layers.marks.marker[] == Makie.to_spritemarker(:circle)
  @test curve.series.probabilities ≈ [0.,0.,2/3]
  @test posteriorplot!(fig[3,1],sources).series.probabilities ≈ [0.5,0.5]
  @test_throws ArgumentError posteriorplot([sources;read_answer(InfectedBy(1,2))])
  # The same study and thinning settings can describe different samples
  # if a chain continued between the two calls to posterior.
  iterate!(fit, 1)
  @test_throws ArgumentError posteriorplot([first(incidence), read_answer(EverInfected(2))])
  @test !isempty(Makie.colorbuffer(fig))
end

@testset "A second episode has two denominators and one source method" begin
  fit = QuestionExamples.competing_histories()
  source = posterior(fit,InfectedBy(1,2;episode=2,estimator=:draw); burnin=0)
  fig = Figure(size=(850,900))
  panel = posteriorplot!(fig[1,1],source)
  @test panel.layers.names == ["B","Outside"]
  @test panel.layers.conditional ≈ [1/2,1/2]
  @test panel.axis.yticks[][2] == ["B","Outside","B","Outside","No second episode"]
  @test panel.layers.unconditional ≈ [1/3,1/3,1/3]
  matrix = transmissionplot!(fig[2,1],source)
  @test occursin("episode 2",matrix.title[])
  @test occursin("draw",matrix.subtitle[])
  @test first(matrix.scene.plots)[3][][3,1] ≈ 1/2
  changed = transmissionplot!(Figure()[1,1],source;episode=1,estimator=:conditional)
  @test occursin("episode 1",changed.title[])
  @test occursin("conditional",changed.subtitle[])
  @test occursin("override",changed.subtitle[])
  @test first(changed.scene.plots)[3][][3,1] == 0
  examples = realizations(MersenneTwister(50),source; strata=(true,false,:undefined),n=3)
  @test plot(examples) isa Figure
  @test !isempty(Makie.colorbuffer(fig))
end

@testset "Six recorded links out of eight and a rate share of two fifths" begin
  people = Population(DataFrame(name=["A","B"]))
  model = TNILM(people, SI(SourceRates(3.,[0. 2.; 0. 0.])); initial=[:I,:S],window=(0.,2.))
  event = Event(42,2,:S=>:I,1.)
  history = History(model,[event])
  study = MCMC(model;fixed_paths=Dict(1=>Event[],2=>[event]))
  rng = MersenneTwister(815)
  for i in 1:8
    parent = i <= 6 ? EpisodeID(1,0) : nothing
    start!(rng,study;history,sources=[Transmission(EpisodeID(2,42),parent)])
  end
  for (method, expected) in ((:conditional,0.4),(:draw,0.75))
    source = posterior(study,InfectedBy(2,1;estimator=method);burnin=0)
    panel = posteriorplot!(Figure()[1,1],source)
    @test first(panel.layers.names) == "A"
    @test panel.axis.yticks[][2] == ["A","Outside"]
    @test panel.layers.unconditional ≈ [expected,1-expected,0]
    @test first(panel.layers.conditional) ≈ expected
    @test posteriorplot!(Figure()[1,1],[source]).series.probabilities ≈ [expected]
    matrix = transmissionplot!(Figure()[1,1],source)
    @test first(matrix.scene.plots)[3][][2,2] ≈ expected
  end
  averaged = posterior(study,InfectedBy(2,1;estimator=:conditional);burnin=0)
  outside = posterior(study,InfectedBy(2,0;estimator=:draw);burnin=0)
  @test_throws ArgumentError posteriorplot([averaged,outside])
end

@testset "Rare but supported episodes still have a conditional distribution" begin
  fit = QuestionExamples.competing_histories()
  q = InfectedBy(1,2;episode=2,estimator=:draw)
  particles = ParticleFit(fit,sampling_plan(fit,q),3,
    [chain.current for chain in fit.markov_chains],[0.,1.,0.],[-800.,0.,-Inf],
    [1,2,1],DataFrame(),0.)
  result = posterior(particles,q)
  fig = Figure(size=(470,920))
  panel = posteriorplot!(fig[1,1],result;wrap=29)
  @test occursin("log probability -800", replace(panel.axis.subtitle[], "\n"=>" "))
  @test panel.layers.conditional == [1.,0.]
  @test panel.layers.unconditional == [0.,0.,1.]
  weights = precisionplot!(fig[2,1],result;wrap=29)
  @test weights.series.conditional_weight == [1.,0.,0.]
  @test occursin("log probability -800", replace(weights.axis.subtitle[], "\n"=>" "))
  @test_throws ArgumentError traceplot(result)
  @test !isempty(Makie.colorbuffer(fig))
end

@testset "Prior keys stay clear of a rapidly rising CDF" begin
  ext = Base.get_extension(Pathogen, :PathogenMakieExt)
  @test ext._cdf_corner(0.01, 4.6, 0.6, log(2), false) === :rb
  @test ext._cdf_corner(0.01, 4.6, 0.6, log(2), true) === :lt
  @test ext._cdf_corner(0., 7., 3.72, 3.5, false) === :lt
end
