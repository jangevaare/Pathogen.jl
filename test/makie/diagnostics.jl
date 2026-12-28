using Test, Random, DataFrames, Pathogen, CairoMakie

@testset "Diagnostics use the sweep numbers, evidence and decisions from core" begin
  graphics = Base.get_extension(Pathogen,:PathogenMakieExt)
  people = Population(DataFrame(name=["A","B"]))
  disease = SIS(SourceRates(0.5,[0.0 1.0; 1.0 0.0]),0.5)
  visits = VisitSchedule([(1,0.25),(1,0.5),(2,1.)]; missed=[false,true,false],
                         sensitivity=0.8,specificity=0.9)
  model = TNILM(people,disease;initial=[:I,:S],window=(0.,1.),observations=visits)
  records = HistoryObservations(model,[true,missing,false])
  problem = InferenceProblem(records;fixed_paths=Dict(1 => Event[],2 => [Event(2,:S=>:I,0.75)]))
  question = InfectedBy(2,1)
  plan = recommend(MersenneTwister(15),problem,question;chains=2,
                   pilot=(refine=0,warmup=0,sweeps=4,batches=2))
  fit = infer(MersenneTwister(88),problem,plan;warmup=2,sweeps=8,save_every=2)
  answer = posterior(fit,question)
  @test answer.draws.sweep == target_draws(fit).sweep == repeat([4,6,8,10],2)
  @test all(value -> value ≈ 2/3,answer.draws.value)
  @test all(!ismissing,answer.draws.value)
  candidates,reasons = graphics._pilot_points(plan)
  @test any(candidates.selected)
  @test first(candidates.error) == 0.0
  @test first(candidates.seconds) == first(plan.assessment.sampler.comparisons.seconds)
  @test !isempty(last(graphics._pilot_points(recommend(problem))))

  replicates = posterior_predictive(MersenneTwister(5),fit,answer;n=12,outbreak=:same)
  check = graphics._predictive_values(records,replicates,nothing,nothing)
  @test check.observed == 1
  @test check.simulated == [count(isequal(true),r.observations.data) for r in replicates]
  @test check.outbreak === :same
  new_outbreak = posterior_predictive(MersenneTwister(8),fit,answer;n=1,outbreak=:new)
  @test_throws ArgumentError predictiveplot(records,[replicates; new_outbreak])
  @test_throws ArgumentError traceplot(fit;component=:unknown)
  @test_throws ArgumentError diagnosticplot(fit;kind=:exchanges)

  figure = Figure(size=(1250,790))
  trace = traceplot!(figure[1,1],answer)
  diagnosticplot!(figure[1,2],fit;kind=:parents)
  pilotplot!(figure[2,1],plan)
  predictiveplot!(figure[2,2],fit,replicates)
  @test trace.xlabel[] == "Completed sweep"
  labelled = Axis(Figure()[1,1];title="Local title")
  @test traceplot!(labelled,answer) === labelled
  @test labelled.title[] == "Local title"
  @test labelled.xlabel[] == "Completed sweep"
  @test traceplot(fit;component=:observation) isa Figure
  @test traceplot(fit,question;occurrence=true) isa Figure
  @test diagnosticplot(fit) isa Figure
  @test pilotplot(recommend(problem)) isa Figure
  @test predictiveplot(records,new_outbreak) isa Figure
  mktempdir() do directory
    for format in ("svg","png")
      file = joinpath(directory,"diagnostics.$format")
      save(file,figure)
      @test filesize(file) > 1000
    end
  end
end
