@testset "Two negative tests, one missed visit and a known acquisition" begin
  people = Population(DataFrame(name=["A", "B"]))
  last_visit = log(4.0)
  known_time = 0.6762752085397787

  disease = DiseaseProcess(:S, :I; infectious=[:I])
  disease[:S, :I] = Acquisition(SourceRates(0.5, [0.0 1.0; 1.0 0.0]))
  disease[:I, :S] = 0.5

  visits = VisitSchedule([(1, last_visit/3), (1, 2 * last_visit/3), (1, last_visit)];
      sensitivity=0.8, specificity=0.9, missed=[false, true, false])

  model = ILM(people, disease; initial=[:S, :S], window=(0.0, last_visit),
              observations=visits)

  # A simulation and a fit use the same process and measurement law.
  data_rng = MersenneTwister(51)
  sim = simulate!(data_rng, Simulation(model))
  synthetic = observe(data_rng, sim)

  # Fit the recorded tests, keeping only B's path fixed.
  records = HistoryObservations(model, [false, missing, false])
  fixed_paths = Dict(2 => [Event(2, :S => :I, known_time)])
  problem = InferenceProblem(records; fixed_paths)

  questions = (EverInfected(1), InfectiousAt(1, last_visit), InfectionDate(1),
               InfectedBy(2, 1), InfectedBy(1, 2))
  reference = interaction_oracle(known_time, 0.8)
  @test reference.acquired ≈ 0.523070369 atol=1e-9
  @test reference.infectious ≈ 0.279601324 atol=1e-9
  @test reference.to_other ≈ 0.135538478 atol=1e-9
  @test reference.from_other ≈ 0.375493754 atol=1e-9
  @test reference.from_other * reference.acquired ≈ 0.196409657 atol=1e-9
  @test ismissing(synthetic.data[2])
  @test problem.hidden == [1]
  pilot = (refine=1, warmup=4, sweeps=8, batches=2)
  plan = recommend(MersenneTwister(52), problem, questions...; chains=2, pilot)
  fit = infer(MersenneTwister(53), problem, plan; warmup=4, sweeps=16)
  @test fit.plan === plan
  @test plan.assessment.rounds == 8
  @test length(plan.starts) == 2
  @test all(chain -> chain.saved_sweeps == [0; 5:20], fit.markov_chains)
  answers = posterior_estimates(fit)
  for (question, row) in zip(questions, eachrow(answers))
    answer = summary(posterior(fit, question))
    @test answer.estimator === row.estimator
    @test isequal(answer.estimate, row.estimate)
    @test answer.draws == row.draws == 32
  end
  for (row, exact) in zip(eachrow(answers), (reference.acquired, reference.infectious))
    if row.estimator === :conditional
      @test row.estimate ≈ exact
    end
  end
  result = posterior(fit, InfectedBy(1,2))
  examples = realizations(MersenneTwister(54), fit, result; n=6)
  @test length(examples) == 6
  @test all(e -> e.state.transmissions === nothing, examples)
  @test all(e -> e.links !== nothing, examples)
  draw = first(fit.markov_chains).current
  audit = logtarget(problem, draw.state; components=true)
  @test audit.value ≈ logtarget(GeneticTarget(), draw.components)
  @test audit.value ≈ Pathogen.loglikelihood(problem, draw.state) + logprior(problem, draw.parameters)
  failed = logtarget(problem, EpidemicState(History(model)); components=true)
  # Cached components from a different history cannot certify that B's
  # known acquisition is present in the proposed reconstruction.
  wrong_history = HistoryDraw(EpidemicState(History(model)), draw.components)
  @test_throws ArgumentError sample_sources(MersenneTwister(55), fit, wrong_history)
  @test failed.value == -Inf
  @test failed.components.failed_check === :path_constraints
  @test ismissing(failed.components.genetic)
end

@testset "A known parent contributes its share of the total rate" begin
  population = Population(DataFrame(name=["A", "B"]))
  process = SI(SourceRates(3.,[0. 2.; 0. 0.]))
  model = TNILM(population, process; initial=[:I,:S], window=(0.,2.))
  history = History(model, [Event(1,2,:S=>:I,1.)])
  state = EpidemicState(history; transmissions=[Transmission(EpisodeID(2,1),EpisodeID(1,0))])
  problem = InferenceProblem(model)
  audit = logtarget(problem, state; components=true)
  @test audit.components.epidemic ≈ log(5.) - 5.
  @test audit.components.source ≈ log(2/5)
  @test audit.value ≈ log(2.) - 5.
  @test logtarget(problem, state; integrate_sources=:all) ≈ log(5.) - 5.
end
