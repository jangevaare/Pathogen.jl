using PhyloModels: JC69, RNASeq
using Distributions: Uniform
using Test, Random, DataFrames, CairoMakie, Pathogen

@testset "The same person can have two distinct episodes" begin
  population = Population(DataFrame(name=["Ada", "Bo"], x=[0.0, 1.0], y=[2.0, 2.4]))
  process = SIS(SourceRates(0.2, [0.0 1.0; 1.0 0.0]), 0.4)
  model = ILM(population, process; initial=[:S,:S], window=(0,4))
  history = History(model, [Event(1, :S => :I, 1), Event(2, :S => :I, 1.5),
    Event(1, :I => :S, 2), Event(1, :S => :I, 3.5)])
  links = [Transmission(EpisodeID(1,1), nothing), Transmission(EpisodeID(2,2), EpisodeID(1,1)),
           Transmission(EpisodeID(1,4), EpisodeID(2,2))]
  state = EpidemicState(history; transmissions=links)
  key = (chain=1, sweep=28)
  example = OutbreakRealization(key, 1., 0., state, links, nothing, :retained, :all, :all, 1., 0., 2.)
  extension = Base.get_extension(Pathogen, :PathogenMakieExt)
  positions = extension._episode_positions(history)
  @test positions[EpisodeID(1,4)] == (time=3.5, number=2)
  @test positions[EpisodeID(1,1)] == (time=1., number=1)
  @test extension._example_heading(example) == "Chain 1, sweep 28"
  names = population.risks.name
  selection = (; time=3.75, person=1, episode=2)
  canvas = Figure(size=(1100,950))
  transitions = processplot!(canvas[1,1], process)
  law = VisitSchedule([(1, 0.5), (2, 1.8), (1, 3.1)]; missed=[false,false,true])
  records = HistoryObservations(model, law, [false,true,missing])
  observations = evidenceplot!(canvas[1,2], records)
  @test observations.yticks[][2] == names
  existing = Axis(canvas[2,1])
  @test epidemicplot!(existing, example; selection...) === existing
  stages = timelineplot!(canvas[2,2], example; labels=names, selection...)
  @test stages.yticks[][2] == names
  network = transmissionplot!(canvas[3,1], example; labels=names, selection...)
  @test network.yticks[][2] == ["Ada","Bo","Outside"]
  locations = locationplot!(canvas[3,2], example; population, selection...)
  @test state.transmissions === links
  @test processplot(model) isa Figure
  @test evidenceplot(records) isa Figure
  @test plot(example; population, labels=names, selection...) isa Figure
  mktempdir() do directory
    for extension in ("svg", "png")
      file = joinpath(directory, "episodes.$extension")
      save(file, canvas)
      @test filesize(file) > 1_000
    end
  end

  # One person appears twice in the leaves, once per episode. The
  # ancestry view uses the same episode IDs as the network above.
  samples = [SequenceSample(k, i, t, RNASeq("A"))
             for (k, (i,t)) in enumerate([(1,1.7), (2,2.8), (1,3.8)])]
  genetic = GeneticData(JC69(0.1), samples)
  forest = genealogy(history, links, genetic)
  sequenced = OutbreakRealization(key, 1., 0., state, links, forest, :retained, :all, :all, 1., 0., 2.)
  tree = genealogyplot!(Figure()[1,1], sequenced; labels=names, selection...)
  for axis in (transitions, observations, stages, network, locations, tree)
    points = filter(p -> p isa Makie.Scatter, axis.scene.plots)
    @test !isempty(points)
    @test all(p -> p.marker[] == Makie.to_spritemarker(:circle), points)
  end
  visits = filter(p -> p isa Makie.Scatter, observations.scene.plots)
  @test length(unique(p.color[] for p in visits)) == 3
  @test length(unique(p.markersize[] for p in visits)) == 2
  @test occursin("Filled circle", transitions.subtitle[])
  @test occursin("Circles", tree.subtitle[])
  @test "Ada · episode 2 · sample 3" in tree.yticks[][2]
  @test length(tree.yticks[][2]) == 3

  paths = Dict(i => collect(events_for(history, i)) for i in 1:2)
  problem = InferenceProblem(model; fixed_paths=paths)
  rng = MersenneTwister(195)
  fit = infer(rng, problem; chains=1, warmup=0, sweeps=4)
  answer = posterior(fit, InfectedBy(1,2; episode=2))
  examples = realizations(rng, fit, answer; n=2, strata=(true,false))
  before = [copy(ex.links) for ex in examples]
  @test all(ex -> ex.provenance === :augmented, examples)
  @test plot(examples) isa Figure
  networks = transmissionplot!(Figure()[1,1], examples)
  @test length(networks) == 2
  @test networks[1].title[] == "Bo → Ada · episode 2"
  @test networks[2].title[] == "Outside → Ada · episode 2"
  @test [ex.links for ex in examples] == before
  @test transmissionplot(answer; episode=2) isa Figure
  @test epidemicplot(answer; quantity=:incidence, times=0:4, examples=1, rng) isa Figure
  @test epidemicplot(answer; quantity=:peak_time) isa Figure
end

@testset "Observation dates, coverage and inferred events have separate marks" begin
  population = Population(DataFrame(name=["Ada", "Bo"]))
  process = SEIR(0.2, 0.5, 0.4)
  visits = VisitSchedule([(1,2.), (1,5.), (2,6.)]; missed=[false,false,true])
  reporting = DelayedReports(:E => :I, Dict(1=>[(2.,6.)]); delay=Uniform(0,2))
  model = ILM(population, process; initial=[:S,:S], window=(0,8),
              observations=IndependentObservations(visits, reporting))
  records = HistoryObservations(model, ([false,true,missing], [Report(1,4.5)]))
  history = History(model, [Event(1, :S => :E, 2.), Event(1, :E => :I, 4.),
                            Event(1, :I => :R, 7.)])
  cases = CaseReports([5.,nothing]; delay=(0,2), latency=(1,3),
                      removals=[9.,nothing], removal_delay=(1,3))
  problem = InferenceProblem(records; constraints=cases)
  ax = evidenceplot!(Figure()[1,1], problem; example=history)
  @test occursin("1.0–3.0", first(ax.yticks[][2]))
  @test occursin("No", last(ax.yticks[][2]))
  extension = Base.get_extension(Pathogen, :PathogenMakieExt)
  @test extension._reported_dates((case_reports=cases,)) ==
    [(person=1, time=5., kind=:onset), (person=1, time=9., kind=:removal)]
  @test evidenceplot(records) isa Figure
end

@testset "Very rare dates and late sequence reports stay visible" begin
  population = Population(DataFrame(name=["Ada"]))
  disease = SI(SourceRates(1., zeros(1,1)))
  model = ILM(population, disease; initial=[:S], window=(0,3))
  fit = MCMC(model)
  rng = MersenneTwister(513)
  start!(rng, fit; history=History(model))
  infection = History(model, [Event(1, :S => :I, 1.)])
  start!(rng, fit; history=infection)
  draws = [chain.current for chain in fit.markov_chains]
  particles = ParticleFit(fit, sampling_plan(fit, InfectionDate(1)), 2, draws,
                          [1., 0.], [0., -800.], [1,2], DataFrame(), 0.)
  canvas = Figure(size=(1100,800))
  dates = epidemicplot!(canvas[1,1], particles; quantity=:first_acquisition)
  @test occursin("log probability -800", dates.subtitle[])
  sources = transmissionplot!(canvas[1,2], particles)
  @test occursin("log probability -800", first(sources.yticks[][2]))

  # A one-pass study can link a later specimen to the only episode.
  # Neither plot should crop the sample at the end of follow-up.
  samples = [SequenceSample(1, 1, 5., RNASeq("A"))]
  genetics = GeneticData(JC69(0.1), samples; root=:first_jump_reports)
  study = PhyloILM(population, disease; initial=[:S], window=(0,3), genetics=genetics)
  evidence = evidenceplot!(canvas[2,1], InferenceProblem(study))
  links = [Transmission(EpisodeID(1,first(infection).id), nothing)]
  state = EpidemicState(infection; transmissions=links)
  forest = genealogy(infection, links, genetics)
  example = OutbreakRealization((chain=1, sweep=1), 1., 0., state, links, forest,
                                :retained, :all, :all, 1., 0., 1.)
  tree = genealogyplot!(canvas[2,2], example)
  @test last(first(evidence.limits[])) > 5.
  @test last(first(tree.limits[])) > 5.
  @test !isempty(Makie.colorbuffer(canvas))
end

if !isdefined(@__MODULE__, :QuestionExamples)
  include(joinpath(@__DIR__, "..", "..", "docs", "examples", "questions", "answers.jl"))
end

@testset "Susceptible before a first infection and again after recovery" begin
  fit = QuestionExamples.competing_histories()
  result = posterior(fit, InfectedBy(1, 2; episode=2, estimator=:draw); burnin=0)
  examples = realizations(MersenneTwister(500), result; n=3, strata=(true, false, :undefined))
  times = [0., 1., 3., 4., 4.5, 6.]
  fig = Figure(size=(780, 760))
  view = stateplot!(fig[1,1], result; person=1, people=[2,1], times, examples, stacked=true,
                    axis=(xlabel="Day", title="Two residents"))
  @test view.overview.title[] == "Two residents"
  @test isempty(view.overview.xlabel[])
  @test view.paths.xlabel[] == "Day"
  @test view.overview.yticks[][2] == ["B", "A"]
  @test Tuple(view.heatmap.colorrange[]) == (0., 1.)
  @test view.table == state_probabilities(result; people=[2,1], times)
  @test view.table.person[1] == 2
  for group in groupby(view.table, [:person,:time])
    @test sum(group.probability) ≈ 1
    @test group.probability ≈ group.with_episode + group.without_episode
  end
  @test length(view.visits) == 1
  @test only(view.visits).marker[] == Makie.to_spritemarker(:circle)
  @test view.visits[1][1][] == [Point2f(5,2)]
  @test length(view.paths.yticks[][2]) == 3
  @test occursin("illustrative histories", lowercase(view.overview.subtitle[]))
  @test view.probabilities isa Axis
  @test !isempty(Makie.colorbuffer(fig))
  @test stateplot(result; person=1, examples) isa Figure

  # At entry both the infectious state and recovery back to S have
  # zero probability. The outer circle must remain visible at (0, 0).
  detail = Figure()
  sparse = stateplot!(detail[1,1], result; person=1, times)
  circles = filter(p -> p isa Makie.Scatter, sparse.probabilities.scene.plots)
  @test length(circles) == 3
  @test all(p -> p.marker[] == Makie.to_spritemarker(:circle), circles)
  tied = filter(p -> first(p[1][]) == Point2f(0,0), circles)
  @test length(tied) == 2
  @test first(tied[1].markersize[]) > first(tied[2].markersize[])
  @test !isempty(Makie.colorbuffer(detail))

  @test_throws ArgumentError stateplot(result; people=[2], person=1)
  @test_throws ArgumentError stateplot(result; examples)
  @test_throws ArgumentError stateplot(result; state=:E)
  @test_throws ArgumentError stateplot(result; person=1, examples=3)
  @test_throws ArgumentError stateplot(result; person=1, burnin=0)
  other = posterior(QuestionExamples.competing_histories(), result.question; burnin=0)
  @test_throws ArgumentError stateplot(other; person=1, examples)
end

@testset "Distinguish exposure from infectiousness in a filtered roster" begin
  roster = ["Person $i" for i in 1:50]
  roster[45] = "Long name for the selected participant"
  population = Population(DataFrame(name=roster))
  visits = VisitSchedule([(2, 1.), (45, 1.5), (45, 3.), (7, 4.)]; missed=[false,false,false,true])
  model = ILM(population, SEIR(0.1, 0.5, 0.4); initial=fill(:S,50), window=(0,5), observations=visits)
  fit = MCMC(model; data=[false,false,true,missing])
  history = History(model, [Event(45,:S=>:E,1.), Event(45,:E=>:I,2.), Event(45,:I=>:R,4.)])
  start!(MersenneTwister(572), fit; history)
  result = posterior(fit, EpisodeCount(45); burnin=0)
  with_theme(theme_dark(); textcolor=:gray90) do
    fig = Figure(size=(390, 760))
    panel = stateplot!(fig[1,1], result; people=[45,7], person=45, state=:E, times=0:5)
    @test length(panel.visits) == 3
    @test panel.heatmap[3][][:,1] == [0.,1.,0.,0.,0.,0.]
    @test occursin("\n", first(panel.overview.yticks[][2]))
    @test !isempty(Makie.colorbuffer(fig))
  end
  entry = stateplot!(Figure()[1,1], fit; people=45, times=[1.,2.,3.], burnin=0)
  @test entry.heatmap[3][][:,1] == [0.,1.,1.]
  @test isnothing(entry.probabilities)
end

@testset "Prevalence paths change at the saved times" begin
  fit = QuestionExamples.competing_histories()
  result = posterior(fit, InfectedBy(1, 2; episode=2, estimator=:draw); burnin=0)
  examples = realizations(MersenneTwister(7), result; n=4, strata=(true,false,:undefined))
  curve = epidemic_trajectory(result; examples)
  ext = Base.get_extension(Pathogen, :PathogenMakieExt)
  paths = ext._example_curves(curve, nothing)
  @test length(paths) == 3
  @test first(paths).number == 2
  @test first(paths).x == [0.,1.,2.,3.,4.,6.]
  @test first(paths).y == [0,1,2,1,2,2]
  fig = Figure(size=(820, 840))
  prevalence = epidemicplot!(fig[1,1], result; examples)
  @test occursin("4 examples", prevalence.subtitle[])
  @test occursin("3 distinct curves", prevalence.subtitle[])
  sparse = epidemicplot!(fig[2,1], result; times=[1.,3.,4.5], examples)
  marks = filter(p -> p isa Makie.Scatter, sparse.scene.plots)
  @test length(marks) > 1
  @test all(p -> p.marker[] == Makie.to_spritemarker(:circle), marks)
  @test all(p -> p.strokewidth[] > 0, marks[2:end])
  peak = epidemicplot!(fig[3,1], result; quantity=:peak_time)
  @test all(p -> p isa Makie.Text, peak.scene.plots)
  @test !isempty(Makie.colorbuffer(fig))
  @test_throws ArgumentError epidemicplot(result; thin=2)
  @test_throws ArgumentError epidemicplot(result; examples=2)
end

@testset "Unassigned case dates remain dates" begin
  population = Population(DataFrame(name=["A","B","C"]))
  model = ILM(population, SI(0.5); initial=fill(:S,3), window=(0.,4.))
  cases = UnorderedCaseDates([1,2], [1.,3.])
  evidence = evidenceplot!(Figure()[1,1], InferenceProblem(model; constraints=cases))
  @test all(occursin("date unassigned", label) for label in evidence.yticks[][2][1:2])
  @test occursin("No", last(evidence.yticks[][2]))
  @test last(evidence.scene.plots)[1][] == cases.dates
end
