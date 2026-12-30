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
  @test selected == selected_histories(fit;thin=2)
  for column in (:chain,:sweep,:weight,:logweight)
    values = result.draws[!,column]
    original = last(values)
    values[end] += 1
    @test_throws ArgumentError selected_histories(result)
    values[end] = original
  end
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
  # Interior bins exclude the first edge, include the right edge and
  # do not bring later acquisitions back into the selected window.
  cuts = [1.,1.25,1.5,2.75,3.]
  history = first(selected).state.history
  reference = episode_incidence(history,cuts;external=:local).local_cases
  @test epidemic_trajectory(history;quantity=:incidence,times=cuts).table.count == reference
  @test epidemic_trajectory(result;quantity=:incidence,times=cuts).table.mean == reference
  full = epidemic_trajectory(result; times=0:4,distribution=true)
  @test full.table == prevalence.table
  @test full.distribution.count == [0,1,1,1,2]
  @test full.distribution.time == full.table.time
  @test all(isone,full.distribution.probability)
  # Unequal bin widths and both episodes of the same person.
  bins = epidemic_trajectory(result;quantity=:incidence,times=[0.,1.5,3.,4.],distribution=true)
  @test bins.distribution.left == [0.,1.5,3.]
  @test bins.distribution.right == [1.5,3.,4.]
  @test bins.distribution.count == [2,0,1]
  @test all(iszero,bins.distribution.log_probability)
  @test incidence.table.left == [0, 1, 2, 3]
  @test_throws ArgumentError epidemic_trajectory(fit; times=-1:4)
  states = state_probabilities(result;people=1,times=0:4)
  reordered = state_probabilities(fit;people=[2,1],times=0:4,thin=2)
  @test filter(row -> row.person == 1,reordered) == states
  @test unique(reordered.person) == [2,1]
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
    mass = epidemic_trajectory(source;times=0:2,distribution=true).distribution
    @test mass.time == [0,1,1,2,2]
    @test mass.count == [0,0,1,0,1]
    @test mass.probability == [1.,1.,0.,1.,0.]
    @test mass.log_probability == [0.,0.,-800.,0.,-800.]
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

@testset "Count probabilities use every supported history at each time" begin
  people = Population(DataFrame(id=1:2))
  model = ILM(people,SI(0.5);initial=[:S,:S],window=(0.,3.))
  fit = MCMC(model)
  for events in (Event[],[Event(1,:S=>:I,1.),Event(2,:S=>:I,2.)])
    start!(MersenneTwister(84),fit;history=History(model,events))
  end
  grid = [0.,1.,2.5,3.]
  unweighted = epidemic_trajectory(fit;times=grid,burnin=0,distribution=true)
  @test unweighted.distribution.count == [0,0,1,0,2,0,2]
  @test unweighted.distribution.probability == [1.,fill(.5,6)...]
  paths = epidemic_trajectory(fit;times=grid,burnin=0,examples=12,rng=MersenneTwister(3)).paths
  for path in paths
    @test path.counts == epidemic_trajectory(path.history;times=grid).table.count
  end
  absent, present = [chain.current for chain in fit.markov_chains]
  q = InfectionDate(1)
  weights = [.125,.5,.375]
  samples = ParticleFit(fit,sampling_plan(fit,q),3,[present,absent,absent],weights,
                        log.(weights),[1,2,3],DataFrame(),0.)
  answer = posterior(samples,q)
  for source in (samples,answer)
    curve = epidemic_trajectory(source;times=grid,distribution=true)
    @test curve.distribution.count == [0,0,1,0,2,0,2]
    @test curve.distribution.probability ≈ [1.,.875,.125,.875,.125,.875,.125]
    @test exp.(curve.distribution.log_probability) ≈ curve.distribution.probability
    for (t,g) in zip(eachrow(curve.table),groupby(curve.distribution,:time))
      @test sum(g.probability) ≈ 1.
      @test sum(g.count .* g.probability) ≈ t.mean
    end
    inc = epidemic_trajectory(source;quantity=:incidence,times=[0.,2.,3.],distribution=true)
    @test inc.distribution.count == [0,2,0]
    @test inc.distribution.probability ≈ [.875,.125,1.]
    susceptible = epidemic_trajectory(source;state=:S,times=grid,distribution=true)
    @test susceptible.distribution.count == [2,1,2,0,2,0,2]
    @test susceptible.distribution.probability ≈ [1.,.125,.875,.125,.875,.125,.875]
  end
end

@testset "Selected trajectories agree with the full roster on centered dates" begin
  people = Population(DataFrame(id=1:9))
  model = ILM(people,SIS(0.4,0.2);initial=[:I;fill(:S,8)],window=(-2.,3.))
  fit = MCMC(model)
  for date in (0.,0.5)
    events = [Event(1,:I=>:S,-1.),Event(9,:S=>:I,date),
              Event(1,:S=>:I,1.),Event(9,:I=>:S,2.)]
    start!(MersenneTwister(57),fit;history=History(model,events))
  end
  times = [-2.,-1.,-0.,0.75,1.,2.,3.]
  roster = state_probabilities(fit;times,burnin=0)
  selected = state_probabilities(fit;times,people=[9,1],burnin=0)
  @test selected == vcat(roster[roster.person .== 9,:],roster[roster.person .== 1,:])
  active = selected[selected.state .== :I,:]
  @test active.infectious[active.person .== 9] == [0.,0.,0.5,1.,1.,0.,0.]
  @test all(isone,active.ever_infected[active.person .== 1])
end

@testset "Incidence bins must be representable within follow-up" begin
  window = (1.,nextfloat(1.))
  m = ILM(Population(DataFrame(id=[1])),SI(0.5);initial=[:S],window)
  h = History(m)
  fit = MCMC(m;fixed_paths=Dict(1=>Event[]))
  start!(StableRNG(741),fit;history=h)
  @test_throws ArgumentError epidemic_trajectory(h;quantity=:incidence)
  @test_throws ArgumentError epidemic_trajectory(fit;quantity=:incidence,burnin=0)
  @test epidemic_trajectory(h;quantity=:incidence,times=window).table.count == [0]
  @test epidemic_trajectory(fit;quantity=:incidence,burnin=0,times=window).table.mean == [0.]
end
