using PhyloModels: JC69, DNASeq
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
  @test answer.estimator == only(plan.estimators)
  @test summary(answer).estimate ≈ only(posterior_estimates(fit).estimate)
  averaged = posterior(fit,InfectedBy(2,1;estimator=:conditional))
  @test all(value -> value ≈ 2/3,averaged.draws.value)
  @test all(!ismissing,answer.draws.value)
  candidates,reasons = graphics._pilot_points(plan)
  @test any(candidates.selected)
  panel = pilotplot!(Figure()[1,1],plan)
  @test occursin("time × error²",panel.subtitle[])
  @test occursin("outlined circle",panel.subtitle[])
  marks = filter(p -> p isa Makie.Scatter, panel.scene.plots)
  @test length(marks) == nrow(candidates)
  @test all(p -> p.marker[] == Makie.to_spritemarker(:circle), marks)
  @test [p.strokewidth[] > 0 for p in marks] == candidates.selected
  @test [p.color[] for p in marks] == Makie.to_color.(graphics.colour.(candidates.candidate))
  @test !occursin("excluded",panel.subtitle[])
  scores = candidates.seconds .* candidates.error.^2
  @test only(scores[candidates.selected]) ≈ minimum(scores)
  labels = graphics._pilot_labels(plan)
  @test any(s -> occursin("sampled link",s),values(labels))
  @test any(s -> occursin("averaged link",s),values(labels))
  existing = Axis(Figure()[1,1];title="Pilot comparison")
  @test pilotplot!(existing,plan) === existing
  @test existing.title[] == "Pilot comparison"
  @test any(iszero,candidates.error)
  for row in eachrow(candidates)
    group = filter(r -> r.candidate == row.candidate,plan.assessment.sampler.comparisons)
    @test row.seconds == first(group.seconds)
  end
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
  precision = precisionplot!(Figure()[1,1],answer)
  @test precision.axis.ylabel[] == trace.ylabel[]
  @test first(precision.layers.marks)[1][] == first(trace.scene.plots)[1][]
  @test occursin("Monte Carlo standard error",precision.axis.subtitle[])
  @test occursin("ESS for the mean",precision.axis.subtitle[])
  @test !occursin("For occurrence",precision.axis.subtitle[])
  raw = posterior(fit,InfectedBy(2,1;estimator=:draw))
  original = copy(raw.draws.value)
  progress_figure = Figure()
  progress = precisionplot!(progress_figure[1,1],raw;running=true)
  key = only(filter(b -> b isa Legend,progress_figure.content))
  @test key.orientation[] === :horizontal
  @test !isempty(Makie.colorbuffer(progress_figure))
  keybox = key.layoutobservables.computedbbox[]
  @test maximum(keybox)[2] <= minimum(progress.axis.scene.viewport[])[2]
  @test isempty(filter(b -> b isa Legend,traceplot(answer;legend=false).content))
  @test only(filter(b -> b isa Legend,traceplot(fit).content)).orientation[] === :horizontal
  @test progress.axis.ylabel[] == "Running mean"
  @test isequal(progress.answer,summary(raw))
  @test original == raw.draws.value
  for (j,line) in enumerate(progress.layers.marks)
    values = Float64.(original[raw.draws.chain .== j])
    @test last.(line[1][]) ≈ cumsum(values) ./ eachindex(values)
  end
  @test isequal(graphics._running_means!([NaN,0.,NaN,1.]),[NaN,0.,NaN,.5])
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

@testset "An absent episode cannot win a comparison" begin
  graphics = Base.get_extension(Pathogen,:PathogenMakieExt)
  people = Population(DataFrame(id=1:2))
  model = TNILM(people,SIS(SourceRates(0.5,ones(2,2)),0.5);
                initial=[:I,:S],window=(0.,2.))
  paths = Dict(1 => Event[], 2 => [Event(2,:S => :I,1.)])
  problem = InferenceProblem(model; fixed_paths=paths)
  absent = InfectedBy(2,1; episode=2)
  plan = recommend(MersenneTwister(52),problem,absent;chains=2,
                   pilot=(refine=0,warmup=0,sweeps=4,batches=2))
  @test plan.assessment.status === :inconclusive
  points,reasons = graphics._pilot_points(plan)
  @test isempty(points)
  @test all(reason -> occursin("no supported episode",reason),reasons)
  panel = pilotplot!(Figure()[1,1],plan)
  @test panel.title[] == "No ranking available"
  @test occursin("no supported episode",panel.subtitle[])
end

@testset "Exchange counts include times between saved cold states" begin
  people = Population(DataFrame(id=1:2))
  samples = [SequenceSample(1,1,2.0,DNASeq("A")),
             SequenceSample(2,2,3.0,DNASeq("C"))]
  genetics = GeneticData(JC69(0.25),samples)
  model = PhyloILM(people,SI(SourceRates(0.5,ones(2,2)));
                   initial=[:I,:S],window=(0.,4.),genetics)
  paths = Dict(1 => Event[], 2 => [Event(2,:S => :I,1.5)])
  problem = InferenceProblem(model; fixed_paths=paths)
  run = infer(MersenneTwister(72),problem;questions=InfectedBy(2,1),chains=1,
              warmup=0,sweeps=4,save_every=2,algorithm=:tempering,
              options=(powers=(1.,0.),swap_every=1))
  diagnostics = tempering_diagnostics(run)
  @test only(diagnostics.exchanges.attempts) == 4
  @test target_draws(run).sweep == [2,4]
  figure = Figure(size=(785,610))
  exchange = diagnosticplot!(figure[1,1],run)
  trace = traceplot!(figure[2,1],run;component=:genetic)
  @test startswith(exchange.subtitle[],string(sum(diagnostics.visits.round_trips)))
  @test occursin("cold chains",trace.title[])
  mktempdir() do directory
    file = joinpath(directory,"temperature.svg")
    save(file,figure)
    @test filesize(file) > 1000
  end
end
