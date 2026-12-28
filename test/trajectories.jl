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
  # The same chain and sweep numbers can occur in unrelated fits.
  other = deepcopy(fit)
  @test_throws ArgumentError saved_outbreak(other, first(selected))
  @test_throws ArgumentError saved_outbreak(result, first(selected_histories(other)))
  excluded = selected_histories(fit)[2]
  @test excluded.key.sweep == 2
  @test_throws ArgumentError saved_outbreak(result, excluded)
  @test saved_outbreak(fit, excluded).state === excluded.state
  @test_throws ArgumentError saved_outbreak(result, merge(first(selected),(weight=1.,)))
  @test outbreak_measures(first(selected).state.history) ==
    (people=2, episodes=3, first_acquisition=1., peak=2, peak_time=1.5)
  one_path = epidemic_trajectory(first(selected).state.history)
  @test one_path.table.time == [0, 1, 1.5, 2, 3.5, 4]
  @test one_path.table.count == [0, 1, 2, 1, 2, 2]
  examples = realizations(MersenneTwister(15),result;n=1)
  prevalence = epidemic_trajectory(result;times=0:4,examples)
  @test only(prevalence.paths).key == only(examples).key
  @test only(prevalence.paths).history === only(examples).state.history
  @test_throws ArgumentError epidemic_trajectory(fit;examples)
  @test_throws ArgumentError epidemic_trajectory(fit;examples=1)
  @test_throws ArgumentError epidemic_trajectory(other;examples)
  @test prevalence.table.mean == [0, 1, 1, 1, 2]
  @test prevalence.table.lower == prevalence.table.upper == only(prevalence.paths).counts
  @test epidemic_trajectory(fit; state=:S, times=0:4).table.mean == [2,1,1,1,0]
  incidence = epidemic_trajectory(fit; quantity=:incidence, times=0:4)
  @test incidence.table.mean == [1, 1, 0, 1]
  @test incidence.table.left == [0, 1, 2, 3]
  @test_throws ArgumentError epidemic_trajectory(fit; times=-1:4)
  states = state_probabilities(result;people=1,times=0:4)
  @test states.with_episode + states.without_episode ≈ states.probability
  @test all(states.estimator .== :draw)
  @test all(sum(g.probability) ≈ 1 for g in groupby(states,[:person,:time]))
  susceptible = filter(row -> row.state == :S,states)
  @test susceptible.probability == [1.,0.,1.,1.,0.]
  @test susceptible.with_episode == [0.,0.,1.,1.,0.]
  @test susceptible.acquired == [0.,1.,1.,1.,1.]
  @test susceptible.infectious == [0.,1.,0.,0.,1.]
  @test_throws ArgumentError state_probabilities(result;times=[-1])
  peak = outbreak_distribution(result,:peak_time)
  @test summary(peak).estimate == 1.5
  @test peak.draws.sweep == result.draws.sweep
  @test peak.distribution.values == [1.5]
  @test peak.distribution.cdf == [1.]
  @test_throws ArgumentError outbreak_distribution(result,:peak_time;burnin=0)
  edges = transmission_probabilities(result; episode=2)
  @test edges.probability[edges.recipient .== 1] == [0.5, 0.0, 0.5]
  @test all(ismissing, edges.probability[edges.recipient .== 2])
  @test all(iszero, edges.occurrence[edges.recipient .== 2])
end


@testset "Examples omit impossible particles and keep rare ones on the log scale" begin
  people = Population(DataFrame(id=[1]))
  model = ILM(people,SI(0.5); initial=[:S],window=(0.,2.))
  fit = MCMC(model)
  for events in (Event[], [Event(1,:S => :I,1.)])
    start!(MersenneTwister(8),fit;history=History(model,events))
  end
  question = InfectionDate(1)
  plan = sampling_plan(fit,question)
  absent, present = [chain.current for chain in fit.markov_chains]
  draws = [present,absent,present]
  particles = ParticleFit(fit,plan,3,draws,[0.,1.,0.],[-Inf,0.,-800.],[1,2,3],DataFrame(),0.)
  answer = posterior(particles,question)
  @test nrow(answer.draws) == 3
  @test summary(answer).log_occurrence == -800.
  for source in (particles,answer)
    rows = selected_histories(source)
    @test [row.key.particle for row in rows] == [1,2,3]
    @test_throws ArgumentError saved_outbreak(source,first(rows))
    @test saved_outbreak(source,last(rows)).key == (particle=3,ancestor=3)
    @test last(rows).logweight == -800.
    curve = epidemic_trajectory(source;times=0:2,examples=3,rng=MersenneTwister(17))
    @test [path.key.particle for path in curve.paths] == [2,2,2]
    @test curve.table.mean == [0.,0.,0.]
    date = outbreak_distribution(source,:first_acquisition)
    @test summary(date).log_occurrence == -800.
    @test date.distribution.cdf == [1.]
    @test date.distribution.values == [1.]
    rare = realizations(MersenneTwister(17),answer;n=1,given=:defined)
    @test only(epidemic_trajectory(source;times=0:2,examples=rare).paths).key.particle == 3
    # Stored particles 1 and 3 have identical states, but particle 1 has
    # no support. A copied key cannot make that history eligible.
    impossible = merge(last(rows),(key=(particle=1,ancestor=1),))
    @test_throws ArgumentError saved_outbreak(source,impossible)
  end
end
