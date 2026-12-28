@testset "Compare introductions and episode assignments across chains" begin
  original, before, (a, b, c, renewed, entry) = introduction_recurrence()
  h, m = before.history, original.problem.model
  fit = MCMC(m; fixed_paths=Dict(i=>events_for(h,i) for i in eachindex(h.initial) if i != 5))
  links = [Transmission(t.child, t.child in (b, c) ? nothing : t.source) for t in before.sources]
  outside = operator_draw(fit, h, links)
  swapped = operator_draw(fit, h, [Transmission(t.child, t.child == b ? renewed : t.source)
                                   for t in before.sources])
  # Different occurrence IDs still describe the same episode and parent.
  h2 = History(h.graph, h.initial, h.window, [Event(e.id+700,e.individual,e.transition,e.time) for e in h])
  later = operator_draw(fit, h2, [Transmission(EpisodeID(t.child.individual,t.child.id+700), t.source)
                                  for t in before.sources])
  short = History(h.graph, h.initial, h.window, h.events[1:end-1])
  missing_b = operator_draw(fit, short, filter(t -> t.child != b, before.sources))
  start!(StableRNG(2122), fit, 2; history=h, sources=before.sources)
  for d in (before, later, missing_b, swapped, before)
    Pathogen._advance!(fit.markov_chains[1], d, 1)
  end
  for d in (outside, outside, outside, outside, before)
    Pathogen._advance!(fit.markov_chains[2], d, 1)
  end
  report = transmission_diagnostics(fit)
  @test report.trace.introductions == [1,1,1,1,1,3,3,3,3,1]
  @test report.chains.decreases == [0,1]
  @test report.introductions.draws == [5,1,4]
  @test report.overlap.shared_mass ≈ [0.2]
  @test report.overlap.distance ≈ [0.8]
  @test report.chains.parent_switches == [1,2]
  @test report.chains.occurrence_switches == [2,0]
  row = filter(r -> r.person == 5 && r.episode == 2, report.conflicts)
  @test row.occurrence_gap[1] ≈ 0.2
  @test row.external_gap[1] ≈ 0.8
  @test row.source_gap[1] ≈ 0.8
  @test report.pairs.person1 == [5] && report.pairs.episode1 == [2]
  @test report.pairs.person2 == [6] && report.pairs.episode2 == [1]
  @test report.pairs.shared_n == [4] && report.pairs.external_n == [5]
  @test report.pairs.contrast ≈ [0.55]
  selected = Pathogen._targeted_links(report,0.5,1,1)
  @test first(selected) === JointIntroductions(pair=(5,6), episodes=(2,1))
  @test last(selected) === ResampleSources(5; episode=2)
  @test isempty(Pathogen._targeted_links(report,0.9,1,1))
  origins = filter(r -> r.person == 5 && r.episode == 2 && r.chain == 1, report.parents)
  @test origins.source == [1,2] && origins.source_episode == [1,0]
  @test origins.probability ≈ [0.25,0.75]
  few = transmission_diagnostics(fit; min_present=5)
  @test nrow(few.pairs) == 0 && count(ismissing,few.conflicts.source_gap) == 1
  @test nrow(transmission_diagnostics(fit; max_cases=1).pairs) == 0
  @test transmission_diagnostics(fit; thin=3).trace.sweep == [1,4,1,4]
  @test_throws ArgumentError transmission_diagnostics(fit; min_present=0)
  @test_throws ArgumentError transmission_diagnostics(fit; max_cases=-1)
  vector = MCMC(EpidemicModel(ILM, SI, Population(DataFrame(id=[1])), [:S], (0.,2.),
                              (infection=0.5,)))
  @test_throws ArgumentError transmission_diagnostics(vector; burnin=0)
end

@testset "Missing parent comparisons and empty histories" begin
  pop = Population(DataFrame(id=1:2))
  m = EpidemicModel(TNILM,SI,pop,[:I,:S],(0.,3.),(infection=SourceRates(0.1,ones(2,2)),))
  fit = MCMC(m)
  h = History(m.graph,m.initial,m.window)
  start!(StableRNG(1245), fit; history=h)
  report = transmission_diagnostics(fit; burnin=0)
  @test report.chains.maximum == [0]
  @test nrow(report.parents) == nrow(report.episodes) == nrow(report.conflicts) == 0
  seed = History(m.graph,m.initial,m.window,[Event(11,2,:infection,2.)])
  start!(StableRNG(1246), fit; history=seed)
  report = transmission_diagnostics(fit; burnin=0)
  @test ismissing(report.episodes.external[1])
  @test report.conflicts.occurrence_gap == [1.]
  @test ismissing(report.conflicts.source_gap[1])
end

@testset "Agreement on marginal sources can conceal incompatible networks" begin
  fit, draw, (a,b,c,renewed,entry) = introduction_recurrence()
  start!(StableRNG(84),fit,2;history=draw.history,sources=draw.sources)
  for (i,patterns) in enumerate((((),(b,c)), ((b,),(c,))))
    for outside in patterns
      links = [Transmission(t.child,t.child in outside ? nothing : t.source) for t in draw.sources]
      d = operator_draw(fit,draw.history,links)
      Pathogen._advance!(fit.markov_chains[i],d,1)
    end
  end
  results = transmission_diagnostics(fit)
  @test all(iszero, results.conflicts.source_gap)
  @test results.overlap.distance == [1.]
  @test results.overlap.shared_mass == [0.]
end
