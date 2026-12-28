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
  example = OutbreakRealization(key, 1., 0., state, links, nothing, :retained, :all, 1., 0., 2.)
  extension = Base.get_extension(Pathogen, :PathogenMakieExt)
  positions = extension._episode_positions(history)
  @test positions[EpisodeID(1,4)] == (time=3.5, number=2)
  @test positions[EpisodeID(1,1)] == (time=1., number=1)
  @test extension._example_heading(example) == "Chain 1, sweep 28"
  names = population.risks.name
  selection = (; time=3.75, person=1, episode=2)
  canvas = Figure(size=(1100,950))
  processplot!(canvas[1,1], process)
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
  locationplot!(canvas[3,2], example; population, selection...)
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
  sequenced = OutbreakRealization(key, 1., 0., state, links, forest, :retained, :all, 1., 0., 2.)
  tree = genealogyplot!(Figure()[1,1], sequenced; labels=names, selection...)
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
  @test length(transmissionplot!(Figure()[1,1], examples)) == 2
  @test [ex.links for ex in examples] == before
  @test transmissionplot(answer; episode=2) isa Figure
  @test epidemicplot(answer; quantity=:incidence, times=0:4, examples=1) isa Figure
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
                                :retained, :all, 1., 0., 1.)
  tree = genealogyplot!(canvas[2,2], example)
  @test last(first(evidence.limits[])) > 5.
  @test last(first(tree.limits[])) > 5.
  @test !isempty(Makie.colorbuffer(canvas))
end
