@testset "A change of state and the sources of infection have different axes" begin
  people = Population(DataFrame(name=["A", "B"]))
  contacts = [0.0 0.8; 0.3 0.0]
  disease = SIS(SourceRates(0.2, contacts), 0.4)
  model = ILM(people, disease; initial=[:S, :I], window=(0, 5))
  states = [:S, :I]
  @test generator(model, (;), 1, states) ≈ [-0.5 0.5; 0.4 -0.4]
  @test generator(model, (;), 2, [:I, :I]) ≈ [-1.0 1.0; 0.4 -0.4]
  @test states == [:S, :I]
  contacts[2, 1] = 8.0
  disease[:I, :S] = 0.0
  @test generator(model, (;), 1, states) ≈ [-0.5 0.5; 0.4 -0.4]
  @test disease[:I, :S] == 0.0

  staged = SEIR(1.0, 2.0, 3.0)
  @test_throws KeyError staged[:R, :S]
  @test_throws ArgumentError staged[:R, :unknown]
  @test_throws ArgumentError staged[:R, :R] = 0.1
  @test_throws DomainError staged[:R, :S] = -1
  staged[:R, :S] = (p, pop, i, states, period) -> states[i] == :R ? period : 0
  changing = ILM(people, staged; initial=[:E, :I], window=(0, 5), changes=[2.0])
  @test generator(changing, (;), 1, [:E, :I], 2)[4,1] == 2.0
  @test_throws ArgumentError generator(changing, (;), 1, [:E, :I], 3)
  @test changing.graph.episode_states == Set([:E, :I])
  @test_throws ArgumentError TNILM(people, staged; initial=[:E, :I], window=(0, 5))

  for disease in (SI(1), SIR(1,2), SEI(1,2), SEIR(1,2,3),
                  SIS(1,2), SIRS(1,2,3), SEIRS(1,2,3,4))
    @test disease isa DiseaseProcess
    @test count(edge -> edge.acquisition, disease.transitions) == 1
  end
end

@testset "Each acquisition has a cause and an editing ID" begin
  people = Population(DataFrame(name=["A"]))
  disease = DiseaseProcess(:S, :I; infectious=[:I])
  disease[:S, :I, :community] = Acquisition(0.4)
  disease[:S, :I, :household] = Acquisition(0.3)
  disease[:I, :S] = 0.9
  model = ILM(people, disease; initial=[:S], window=(0, 5))
  @test generator(model, (;), 1, [:S]) ≈ [-0.7 0.7; 0.9 -0.9]
  @test_throws ArgumentError disease[:S, :I]
  @test_throws ArgumentError History(model, [Event(1, :S => :I, 1.0)])
  events = [Event(1, (:S, :I, :community), 1.0), Event(1, 1, :I => :S, 2.0),
            Event(1, (:S, :I, :household), 3.0)]
  path = History(model, events)
  @test [e.id for e in path] == [2, 1, 3]
  @test state_at(path, 1, 3; side=:left) == :S
  @test state_at(path, 1, 3) == :I
  @test length(collect(acquisitions(path, 1))) == 2
  @test last(retime(path, 3, 3.2).events).id == 3
  coverage = Dict(1 => [(0.0, 5.0)])
  reports = DelayedReports((:S, :I, :household), coverage; delay=Uniform(0, 1))
  @test observation_loglikelihood(path, reports, [Report(1, 3.5)]) == 0.0
  combined = DelayedReports(AllCauses(:S, :I), coverage; delay=Uniform(0, 1), recurrent=true)
  @test observation_loglikelihood(path, combined, [Report(1,1.5), Report(1,3.5)]) == 0.0
end

@testset "Validate each source of risk before inference" begin
  people = Population(DataFrame(name=["A", "B"]))
  for invalid in (SourceRates([0.2, NaN], zeros(2,2)),
                  SourceRates(0., [0. -0.2; 0.2 0.]),
                  SourceRates(0., FactorizedRates([1., Inf], [1.,2.])))
    @test_throws DomainError ILM(people, SI(invalid); initial=[:I,:S], window=(0.,3.))
  end
end

@testset "Changing a rate retains the start of an episode" begin
  people = Population(DataFrame(id=[1]))
  edited = SIS(0.5,0.5)
  edited[:S,:I] = 0.6
  for process in (edited, SIS(0.6,0.5))
    model = ILM(people, process; initial=[:S], window=(0,1))
    @test generator(model, (;), 1, [:S]) ≈ [-0.6 0.6; 0.5 -0.5]
    fit = MCMC(model)
    start!(MersenneTwister(19),fit; history=History(model))
    status = conditional_status(fit, only(fit.markov_chains).current, 1)
    @test status.infectious ≈ 0.6/1.1 * (-expm1(-1.1))
    @test status.ever ≈ -expm1(-0.6)
    path = History(model, [Event(1,:S=>:I,0.1), Event(1,:I=>:S,0.4), Event(1,:S=>:I,0.8)])
    @test length(collect(acquisitions(path))) == 2
  end
  for process in (SI(1), SIR(1,2), SEI(1,2), SEIR(1,2,3),
                  SIS(1,2), SIRS(1,2,3), SEIRS(1,2,3,4))
    dest = process.states[2]
    process[:S,dest] = 0.3
    @test only(filter(t -> t.acquisition, process.transitions)).to == dest
    process[:S,dest] = SourceRates(0.3, [0.0 1.5; 0.2 0.0])
    m = TNILM(Population(DataFrame(id=1:2)),process;initial=[:I,:S],window=(0,1))
    path = History(m,[Event(2,:S=>dest,0.5)])
    @test source_probabilities(m,path)[EpisodeID(2,1)][EpisodeID(1,0)] ≈ 1.5/1.8
  end
end
