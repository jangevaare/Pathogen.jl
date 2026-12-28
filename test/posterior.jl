include(joinpath(@__DIR__,"..","docs","examples","questions","answers.jl"))

@testset "Each question reports its own denominator" begin
  fit = QuestionExamples.competing_histories()
  references = QuestionExamples.questions()
  compared = posterior_estimates(fit, first.(references); burnin=0)
  for (index,(question,expected,mass)) in enumerate(references)
    result = posterior(fit,question;burnin=0)
    answer = summary(result)
    @test answer.estimate ≈ expected
    @test answer.occurrence ≈ mass
    @test answer.estimate == compared.estimate[index]
    @test answer.occurrence == compared.occurrence[index]
    @test result.draws.chain == [1,2,3]
    @test result.draws.sweep == [0,0,0]
    @test isequal(result.draws.value,question_draws(fit,question;burnin=0).value)
    @test result.draws.defined == .!ismissing.(result.draws.value)
    @test result.labels == ["A","B"]
    @test sum(result.distribution.probabilities) ≈ 1
    @test sum(result.distribution.values .* result.distribution.probabilities) ≈ expected
    @test !isempty(result.conditioning) && !isempty(result.label)
    result.outcome === :binary && @test answer.joint_probability ≈ expected*mass
  end
  @test_throws ArgumentError posterior(fit,InfectionDate(1))
  @test_throws ArgumentError CustomQuestion(" ",draw -> 1)
  @test_throws ArgumentError posterior(fit,CustomQuestion("binary",draw -> 2;outcome=:binary);burnin=0)
  @test_throws ArgumentError posterior(fit,CustomQuestion("count",draw -> 1.5;outcome=:count);burnin=0)
  date = posterior(fit,InfectionDate(1;episode=2);burnin=0,level=0.90)
  @test summary(date).lower == 4. && summary(date).upper == 4.5
  @test summary(date).level == 0.90
  absent = posterior(fit,InfectionDate(1;episode=3);burnin=0)
  @test absent.distribution.kind === :empty && isempty(absent.distribution.values)
  @test ismissing(summary(absent).estimate) && !isnothing(summary(absent).diagnostic)
  @test summary(absent).log_occurrence == -Inf
  @test !isnothing(posterior(fit,EverInfected(1);burnin=0).fallback)

  rng = MersenneTwister(45)
  route = TransmissionRoute(1,2,(1,2))
  result = posterior(fit,route;burnin=0)
  examples = realizations(rng,fit,result;n=3,strata=(true,false,:undefined))
  @test getproperty.(examples,:stratum) == [:yes,:no,:undefined]
  @test isequal(getproperty.(examples,:answer),[1.,0.,missing])
  @test [e.key.chain for e in examples] == [1,3,2]
  for example in examples
    draw = fit.markov_chains[example.key.chain].current
    @test example.probability ≈ 1/3
    @test example.key.sweep == 0 && example.provenance === :retained
    @test example.links == draw.sources == example.state.transmissions
    @test only(example.genealogy).episodes == only(genealogy(fit,draw)).episodes
    @test example.links !== draw.sources
  end
  @test first(examples).links[end].source == EpisodeID(2,21)
  @test first(examples).links[end].child == EpisodeID(1,13)
  @test_throws ArgumentError realizations(rng,deepcopy(fit),result)
  @test_throws ArgumentError realizations(rng,fit,absent;given=:defined)
  repeated = only(posterior_predictive(rng,fit,result;outbreak=:same))
  @test repeated.state.history.events == fit.markov_chains[repeated.key.chain].current.history.events
  @test length(repeated.observations.data) == 1
  fresh = only(posterior_predictive(rng,fit,result;outbreak=:new))
  @test fresh.state.history.initial == fit.model.initial
  @test fresh.state.parameters == fit.markov_chains[fresh.key.chain].current.parameters
end

@testset "Conditional averages and complete source assignments" begin
  fit = QuestionExamples.two_introductions()
  count = posterior(fit,IntroductionCount();burnin=0)
  @test summary(count).estimate == 1.
  @test count.distribution.values == [0.,1.,2.]
  @test count.distribution.probabilities ≈ [0.25,0.5,0.25]
  @test summary(count).lower == 0. && summary(count).upper == 2.
  cohort = posterior(fit,ReproductionNumber();burnin=0)
  @test summary(cohort).estimate ≈ 0.25
  @test cohort.distribution.kind === :mean_only && ismissing(summary(cohort).lower)
  rng = MersenneTwister(512)
  for (question,probability) in ((InfectedBy(2,1),0.5),(TransmissionRoute((1,0),2,3),0.25))
    result = posterior(fit,question;burnin=0)
    examples = realizations(rng,fit,result;n=10,strata=(true,false))
    @test getproperty.(examples,:answer) == repeat([1.,0.],5)
    @test getproperty.(examples,:probability) ≈ repeat([probability,1-probability],5)
    @test all(e -> e.provenance === :augmented && isnothing(e.state.transmissions),examples)
    @test all(e -> length(e.links) == 2,examples)
  end
  @test isnothing(only(fit.markov_chains).current.sources)
  impossible = posterior(fit,InfectedBy(2,3);burnin=0)
  @test summary(impossible).estimate == 0.
  @test_throws ArgumentError realizations(rng,fit,impossible;given=true)
  total = ILM(Population(DataFrame(id=[1])),SI(1.); initial=[:S],window=(0.,2.))
  plain = start!(rng,MCMC(total);history=History(total))
  result = posterior(plain,EpisodeCount(1);burnin=0)
  @test only(realizations(rng,plain,result;n=1)).provenance === :unavailable
end

# Exercise the lower endpoint of the uniform random number generator.
struct FirstPossibleChoice <: Random.AbstractRNG end
Random.rand(::FirstPossibleChoice) = 0.

@testset "Normalize after conditioning on rare particle answers" begin
  fit = QuestionExamples.competing_histories()
  draws = [chain.current for chain in fit.markov_chains]
  route = TransmissionRoute(1,2,(1,2))
  plan = sampling_plan(fit,route)
  weights = [0.2,0.4,0.4,0.]
  particles = ParticleFit(fit,plan,3,draws[[1,2,3,1]],weights,log.(weights),[1,2,1,3],DataFrame(),0.)
  result = posterior(particles,route)
  @test result.draws.ancestor == [1,2,1,3]
  @test result.draws.particle == [1,2,3,4]
  @test summary(result).estimate ≈ 1/3
  @test summary(result).occurrence ≈ 0.6
  @test summary(result).joint_probability ≈ 0.2
  @test summary(result).effective_particles ≈ 9/5
  @test summary(result).effective_lineages ≈ 1
  @test ismissing(summary(result).mcse) && ismissing(summary(result).rhat)
  rare = ParticleFit(fit,plan,2,draws[[2,1]],[1.,0.],[0.,-800.],[1,2],DataFrame(),0.)
  conditional = posterior(rare,route)
  @test summary(conditional).estimate == 1.
  @test summary(conditional).log_occurrence == -800.
  @test occursin("log probability -800", repr(conditional))
  @test occursin("log joint probability -800", repr(conditional))
  @test conditional.distribution.probabilities == [0.,1.]
  example = only(realizations(MersenneTwister(13),rare,conditional;n=1,given=true))
  @test example.key == (particle=2,ancestor=2)
  @test example.log_probability == -800.
  boundary = only(realizations(FirstPossibleChoice(),rare,conditional;n=1,given=true))
  @test boundary.key == (particle=2,ancestor=2)
  @test boundary.answer == 1.
end

@testset "Chain precision keeps the original gaps in a conditional answer" begin
  fit = QuestionExamples.competing_histories()
  draws = [chain.current for chain in fit.markov_chains]
  # Each eight-sweep pattern has three undefined dates, three dates at
  # 4 and two dates at 4.5. Give each chain the same batches in a different order.
  pattern = repeat([1,1,2,1,2,2,3,3],4)
  for (index,chain) in enumerate(fit.markov_chains)
    chain.draws = draws[circshift(pattern,2index)]
    chain.saved_sweeps = collect(3:3:96)
  end
  question = InfectionDate(1;episode=2)
  result = posterior(fit,question;burnin=0)
  answer = summary(result)
  @test answer.estimate ≈ 4.2
  @test answer.occurrence ≈ 5/8
  @test result.draws.sweep == repeat(3:3:96,3)
  @test !ismissing(answer.rhat) && answer.effective_samples > 0
  # Calculate the influence series directly, including all the zeros at gaps.
  residuals = (coalesce.(result.draws.value,4.2) .- 4.2) ./ (5/8)
  batch_error(values) = std(vec(mean(reshape(values,4,:),dims=1))) / sqrt(24)
  @test answer.mcse ≈ batch_error(residuals)
  @test answer.occurrence_mcse ≈ batch_error(result.draws.defined)
  @test answer.mcse == only(posterior_estimates(fit,question;burnin=0).mcse)
  fit.markov_chains[1].saved_sweeps[2] += 1
  @test ismissing(summary(posterior(fit,question;burnin=0)).mcse)
end
