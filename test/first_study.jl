include("../docs/examples/sis/first_study.jl")
@testset "Two negative tests, one missed visit and a known acquisition" begin
  study = TwoPersonStudy.study()
  reference = interaction_oracle(study.known_time, 0.8)
  @test reference.acquired ≈ 0.523070369 atol=1e-9
  @test reference.infectious ≈ 0.279601324 atol=1e-9
  @test reference.to_other ≈ 0.135538478 atol=1e-9
  @test reference.from_other ≈ 0.375493754 atol=1e-9
  @test reference.from_other * reference.acquired ≈ 0.196409657 atol=1e-9
  @test ismissing(study.synthetic.data[2])
  @test study.problem.hidden == [1]
  fit = infer(MersenneTwister(53), study.records; study.questions, study.fixed_paths,
              warmup=4, sweeps=16, chains=2)
  @test posterior_estimates(fit).estimate[1:2] ≈ [reference.acquired, reference.infectious]
  result = posterior(fit, InfectedBy(1,2))
  examples = realizations(MersenneTwister(54), fit, result; n=6)
  @test length(examples) == 6
  @test all(e -> e.state.transmissions === nothing, examples)
  @test all(e -> e.links !== nothing, examples)
  draw = first(fit.markov_chains).current
  audit = logtarget(study.problem, draw.state; components=true)
  @test audit.value ≈ logtarget(GeneticTarget(), draw.components)
  @test audit.value ≈ Pathogen.loglikelihood(study.problem, draw.state) + logprior(study.problem, draw.parameters)
  failed = logtarget(study.problem, EpidemicState(History(study.model)); components=true)
  # Cached components from a different history cannot certify that B's
  # known acquisition is present in the proposed reconstruction.
  wrong_history = HistoryDraw(EpidemicState(History(study.model)), draw.components)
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
