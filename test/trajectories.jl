@testset "Whole curves preserve episode counts and the selected draws" begin
  people = Population(DataFrame(name=["A", "B"]))
  process = SIS(SourceRates(1.0, [0.0 1.0; 1.0 0.0]), 0.5)
  model = ILM(people, process; initial=[:S, :S], window=(0, 4))
  cases = Dict(1 => [Event(1, :S => :I, 1), Event(1, :I => :S, 2),
                     Event(1, :S => :I, 3.5)],
               2 => [Event(2, :S => :I, 1.5)])
  problem = InferenceProblem(model; fixed_paths=cases)
  fit = infer(MersenneTwister(17), problem; chains=1, warmup=0, sweeps=4)
  result = posterior(fit, EpisodeCount(1); thin=2)
  selected = selected_histories(result)
  saved = saved_outbreak(result, first(selected))
  @test saved.key == first(selected).key
  @test saved.links === nothing && saved.provenance === :unavailable
  @test [s.key.sweep for s in selected] == result.draws.sweep
  @test [s.weight for s in selected] == [0.5, 0.5]
  @test outbreak_measures(first(selected).state.history) ==
    (people=2, episodes=3, first_acquisition=1., peak=2, peak_time=1.5)
  one_path = epidemic_trajectory(first(selected).state.history)
  @test one_path.table.time == [0, 1, 1.5, 2, 3.5, 4]
  @test one_path.table.count == [0, 1, 2, 1, 2, 2]
  prevalence = epidemic_trajectory(result; times=0:4, examples=1)
  @test prevalence.table.mean == [0, 1, 1, 1, 2]
  @test prevalence.table.lower == prevalence.table.upper == only(prevalence.paths).counts
  @test epidemic_trajectory(fit; state=:S, times=0:4).table.mean == [2,1,1,1,0]
  incidence = epidemic_trajectory(fit; quantity=:incidence, times=0:4)
  @test incidence.table.mean == [1, 1, 0, 1]
  @test incidence.table.left == [0, 1, 2, 3]
  @test_throws ArgumentError epidemic_trajectory(fit; times=-1:4)
  edges = transmission_probabilities(result; episode=2)
  @test edges.probability[edges.recipient .== 1] == [0.5, 0.0, 0.5]
  @test all(ismissing, edges.probability[edges.recipient .== 2])
  @test all(iszero, edges.occurrence[edges.recipient .== 2])
end
