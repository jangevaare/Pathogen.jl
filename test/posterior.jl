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
  repeated = only(posterior_predictive(rng,result;outbreak=:same))
  @test repeated.state.history.events == fit.markov_chains[repeated.key.chain].current.history.events
  @test length(repeated.observations.data) == 1
  fresh = only(posterior_predictive(rng,fit,result;outbreak=:new))
  @test fresh.state.history.initial == fit.model.initial
  @test fresh.state.parameters == fit.markov_chains[fresh.key.chain].current.parameters
  fit.markov_chains[1].iterations += 1
  @test_throws ArgumentError realizations(rng,result)
  @test_throws ArgumentError posterior_predictive(rng,result)
  @test_throws ArgumentError selected_histories(result)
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
  @test summary(cohort).lower == 0. && summary(cohort).upper == 0.5
  average = posterior(fit,ReproductionNumber();burnin=0,distribution=false)
  @test average.distribution.kind === :mean_only && ismissing(summary(average).lower)
  @test summary(average).estimate == summary(cohort).estimate
  @test posterior(fit,ReproductionNumber(from=2.);burnin=0).distribution.kind === :empty
  @test posterior(fit,ReproductionNumber(cutoff=1.5);burnin=0).distribution.values == [0.]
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
  @test result.draws.conditional_weight ≈ [1/3,0.,2/3,0.]
  @test result.draws.conditional_logweight[2] == -Inf
  @test first(realizations(MersenneTwister(13),result;n=2,given=true)).basis === :saved_outcomes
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
  @test conditional.draws.conditional_weight == [0.,1.]
  source = posterior(rare,InfectedBy(1,2;episode=2,estimator=:draw))
  @test source_probabilities(source).log_occurrence == -800.
  @test first(source_ranking(source).probability) == 1.
  @test first(source_ranking(source).log_joint_probability) == -800.
  @test last(source_ranking(source).log_joint_probability) == -Inf
  rare.logweights[2] = -900.
  @test_throws ArgumentError selected_histories(conditional)
  rare.logweights[2] = -800.
  example = only(realizations(MersenneTwister(13),rare,conditional;n=1,given=true))
  @test example.key == (particle=2,ancestor=2)
  @test example.log_probability == -800.
  boundary = only(realizations(FirstPossibleChoice(),rare,conditional;n=1,given=true))
  @test boundary.key == (particle=2,ancestor=2)
  @test boundary.answer == 1.

  # Both histories contain A's second episode. Only the rare one has B as parent.
  q = InfectedBy(1,2;episode=2,estimator=:draw)
  for logp in (-50.,-800.,-Inf), order in ([1,2],[2,1])
    logs = [logp,0.][order]
    sample = ParticleFit(fit,plan,2,draws[[1,3][order]],exp.(logs),logs,order,DataFrame(),0.)
    answer = posterior(sample,q)
    @test summary(answer).estimate ≈ exp(logp)
    @test summary(answer).log_joint_probability == logp
    @test only(posterior_estimates(sample,q).log_joint_probability) == logp
    @test last(source_ranking(answer).log_joint_probability) == logp
    @test occursin("Log probability given occurrence -800",repr(answer)) == (logp == -800.)
  end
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

@testset "The episode, estimator and sample agree across source summaries" begin
  fit = QuestionExamples.competing_histories()
  q = InfectedBy(1,2;episode=2,estimator=:draw)
  result = posterior(fit,q;burnin=0)
  edge = only(eachrow(filter(r -> r.recipient == 1 && r.source == 2,transmission_probabilities(result))))
  @test edge.episode == 2
  @test edge.occurrence ≈ 2/3
  @test edge.probability ≈ 1/2
  @test edge.joint_probability ≈ 1/3
  @test source_probabilities(result).probabilities[(2,1)] ≈ 1/2
  @test source_probabilities(result).joint_probabilities[(2,1)] ≈ 1/3
  @test all(transmission_probabilities(result;episode=1).episode_override)
  @test all(source_ranking(result).probability .≈ 0.5)
  @test all(source_ranking(result).joint_probability .≈ 1/3)
  @test all(source_ranking(result).complete)
  @test only(source_ranking([result]).probability) ≈ 0.5
  @test !only(source_ranking([result]).complete)
  @test_throws ArgumentError source_ranking([result,result])
  @test_throws ArgumentError source_ranking([result,posterior(fit,InfectedBy(1,0;episode=2);burnin=0)])
  # The genealogy affects the first follow-up link to B. Check against
  # the independent model interface using the other recorded links.
  to_b = posterior(fit,InfectedBy(2,1;estimator=:conditional);burnin=0)
  expected = mean(fit.markov_chains) do chain
    d = chain.current
    source_probabilities(fit.problem.model,d.history,d.parameters;sources=d.sources)[EpisodeID(2,21)][EpisodeID(1,11)]
  end
  @test summary(to_b).estimate ≈ expected
  @test source_probabilities(to_b).probabilities[(1,1)] ≈ expected
  # With both parents supported, power zero leaves their epidemic odds.
  problem = Pathogen._with_target(fit.problem,GeneticTarget(0.))
  auxiliary = typeof(fit)(problem,fit.markov_chains,nothing)
  unweighted = posterior(auxiliary,to_b.question;burnin=0)
  epidemic = mean(1/(1+c.current.parameters.outside) for c in fit.markov_chains)
  @test summary(unweighted).estimate ≈ epidemic
  @test source_probabilities(unweighted).probabilities[(1,1)] ≈ epidemic
  @test only(filter(r -> r.source == 1,source_ranking(to_b)).probability) ≈ expected

  # Make six of eight recorded links come from A. Conditional on the
  # dates and hazards A's share is 2/(2+3), irrespective of those links.
  rng = MersenneTwister(815)
  pop = Population(DataFrame(name=["A","B"]))
  rates = SourceRates(3., [0. 2.; 0. 0.])
  model = TNILM(pop, SI(rates); initial=[:I,:S],window=(0.,2.))
  event = Event(42,2,:S=>:I,1.)
  history = History(model,[event])
  study = MCMC(model;fixed_paths=Dict(1=>Event[],2=>[event]))
  for i in 1:8
    parent = i <= 6 ? EpisodeID(1,0) : nothing
    start!(rng,study;history,sources=[Transmission(EpisodeID(2,42),parent)])
  end
  request = InfectedBy(2,1)
  averaged = posterior(study,request;burnin=0)
  @test summary(averaged).estimate ≈ 0.4
  a = only(eachrow(filter(r -> r.recipient == 2 && r.source == 1,transmission_probabilities(averaged))))
  @test a.probability ≈ 0.4
  @test source_probabilities(averaged).probabilities[(1,0)] ≈ 0.4
  @test source_ranking(averaged).probability ≈ [0.6,0.4]
  @test all(source_ranking(averaged;estimator=:draw).estimator_override)
  example = only(realizations(rng,averaged;n=1,given=true))
  @test example.basis === :saved_outcomes
  @test example.probability ≈ 0.75
  plan = sampling_plan(study,request)
  plan.estimators[1] = :draw
  planned = typeof(study)(study.problem,study.markov_chains,plan)
  @test only(posterior_estimates(planned;burnin=0).estimate) ≈ 0.75
  recorded = posterior(planned,request;burnin=0)
  @test recorded.estimator === :draw
  @test source_probabilities(planned,2;burnin=0).probabilities[(1,0)] ≈ 0.75
  @test source_ranking(recorded).probability ≈ [0.75,0.25]
  @test summary(recorded).estimate ≈ 0.75
  @test all(==(:draw),question_draws(planned,request;burnin=0).estimator)
  @test all(==(:draw),summary(planned;burnin=0).estimator)
  compare = InfectedBy(2,1;estimator=:conditional)
  batch = posterior(planned,(request,compare);burnin=0)
  @test [summary(r).estimate for r in batch] ≈ [0.75,0.4]
  @test first(batch).draws.chain === last(batch).draws.chain
  @test posterior(planned,InfectedBy(2,0);burnin=0).estimator === :conditional
  duplicate = sampling_plan(study,request,request)
  duplicate.estimators .= [:draw,:conditional]
  repeated = typeof(study)(study.problem,study.markov_chains,duplicate)
  @test_throws ArgumentError posterior(repeated,request;burnin=0)
  @test [r.estimator for r in posterior(repeated,(request,request);burnin=0)] == [:draw,:conditional]
  @test_throws ArgumentError posterior(study,InfectionDate(2;episode=2);burnin=0)
  children = posterior(QuestionExamples.two_introductions(),ReproductionNumber();burnin=0)
  @test children.distribution.values == [0.,0.5]
  @test children.distribution.probabilities == [0.5,0.5]
end

@testset "Count offspring before mixing histories with different cohort sizes" begin
  fit = QuestionExamples.two_introductions()
  # Enumerate all four equally probable assignments. B can receive from
  # A (entry) or outside. C can receive from B (a new episode) or outside.
  assignments = [(b,c) for b in (:entry,:outside) for c in (:B,:outside)]
  children = [(c == :B)/2 for (b,c) in assignments]
  introductions = [(b == :outside)+(c == :outside) for (b,c) in assignments]
  r, count = posterior(fit,(ReproductionNumber(),IntroductionCount());burnin=0)
  for (result,values) in ((r,children),(count,introductions))
    d = result.distribution
    @test d.values == sort(unique(values))
    @test d.probabilities == [mean(values .== v) for v in d.values]
  end
  rng = MersenneTwister(31)
  for events in ([Event(2,:S=>:I,1.)],Event[])
    start!(rng,fit;history=History(fit.model,events))
  end
  draws = [chain.current for chain in fit.markov_chains]
  plan = sampling_plan(fit,ReproductionNumber())
  weights = [0.4,0.2,0.4]
  particles = ParticleFit(fit,plan,3,draws,weights,log.(weights),[1,2,3],DataFrame(),0.)
  mixture = posterior(particles,ReproductionNumber())
  @test summary(mixture).occurrence ≈ 0.6
  @test summary(mixture).estimate ≈ 1/6
  @test mixture.distribution.values == [0.,0.5]
  @test mixture.distribution.probabilities ≈ [2/3,1/3]

  # B has an entry source and C has a follow-up source. Both can
  # instead be imported, even when seeing either case is very rare.
  logs = [-1.e30,-1.e30,0.]
  rare = ParticleFit(fit,plan,3,draws,[0.,0.,1.],logs,collect(1:3),DataFrame(),0.)
  table = transmission_probabilities(rare)
  for (person,parent) in ((2,(1,0)),(3,(2,1)))
    source = posterior(rare,InfectedBy(person,first(parent)))
    @test summary(source).estimate == 0.5
    @test source_probabilities(source).probabilities == Dict(parent=>0.5,nothing=>0.5)
    @test source_ranking(source).probability == [0.5,0.5,0.]
    column = table[table.recipient .== person,:]
    @test sum(column.probability) == 1.
    @test all(==(-1.e30),column.log_occurrence)
    @test all(iszero,column.joint_probability)
  end
  @test all(ismissing,table.probability[table.recipient .== 1])

  # Child 3 has probability 1/2 of a local source in one history and
  # probability 0 in an equally likely history without child 2.
  third = History(fit.model,[Event(3,:S=>:I,2.)])
  start!(rng,fit;history=third)
  other = last(fit.markov_chains).current
  paired = ParticleFit(fit,plan,3,[draws[1],other,draws[3]],[0.,0.,1.],logs,[1,2,3],DataFrame(),0.)
  transfer = posterior(paired,InfectedBy(3,2))
  @test summary(transfer).estimate == 0.25
  @test transfer.draws.conditional_weight == [0.5,0.5,0.]
  @test source_probabilities(transfer).probabilities[nothing] ≈ 0.75
  @test source_ranking(transfer).probability ≈ [0.75,0.25,0.]
  @test only(posterior_estimates(paired,InfectedBy(3,2)).estimate) == 0.25
  weights = Pathogen._stratum_weights(paired,transfer,:no)
  @test collect(weights.table.weights) ≈ [1/3,2/3]

  # Cohorts can be rarer than the smallest representable probability.
  # Center the weights on histories containing the cohort, in either order.
  for logs in ([-800.,-800. - log(2),0.],[-1.e30,-1.e30,0.],[0.,-log(2),1.e30]),
      ids in ([1,2,3],[3,2,1])
    selected = ParticleFit(fit,plan,3,draws[ids],[0.,0.,1.][ids],logs[ids],ids,DataFrame(),0.)
    offspring, outside = posterior(selected,(ReproductionNumber(),IntroductionCount()))
    p = inv(1+exp(logs[2]-logs[1]))
    @test summary(offspring).occurrence == 0.
    @test summary(offspring).estimate ≈ p/4
    fraction = particle_estimate(selected) do d
      isempty(d.history.events) ? missing : length(d.history.events) == 2
    end
    @test fraction.estimate ≈ p
    @test fraction.log_occurrence == summary(offspring).log_occurrence
    @test fraction.effective_particles ≈ inv(p^2 + (1-p)^2)
    @test offspring.draws.conditional_weight ≈ [p,1-p,0.][ids]
    @test offspring.distribution.values == [0.,0.5]
    @test offspring.distribution.probabilities ≈ [1-p/2,p/2]
    @test summary(outside).estimate == 0.
    @test outside.distribution.values == [0.]
    @test outside.distribution.probabilities == [1.]
  end

  # A nonzero weight can give a zero contribution after multiplication
  # by a child's probability. Do not leave this as a possible outcome.
  for ids in ([1,2],[2,1])
    logs = [-745.,0.][ids]
    selected = ParticleFit(fit,plan,2,draws[ids],exp.(logs),logs,ids,DataFrame(),0.)
    distribution = posterior(selected,ReproductionNumber()).distribution
    @test distribution.values == [0.]
    @test distribution.probabilities == [1.]
  end
end

@testset "A rare source can change a nearly certain count" begin
  pop = Population(DataFrame(id=1:2))
  tiny = 1.e-24
  prior = TransmissionNetworkPrior(ones(2),ones(2,2))
  questions = (IntroductionCount(estimator=:conditional),
               ReproductionNumber(to=1.,estimator=:conditional))
  for tnprior in (nothing,prior), local_rare in (true,false)
    outside,pair = local_rare ? (1.,tiny) : (tiny,1.)
    rates = SourceRates([1.,outside],[0. pair;0. 0.])
    model = TNILM(pop,SI(rates);initial=[:S,:S],window=(0.,3.),tnprior)
    history = History(model,[Event(1,:S=>:I,1.),Event(2,:S=>:I,2.)])
    fit = start!(MersenneTwister(132),MCMC(model);history)
    introductions,children = posterior(fit,questions;burnin=0)
    @test introductions.distribution.values == [1.,2.]
    @test children.distribution.values == [0.,1.]
    rare = local_rare ? 1 : 2
    @test introductions.distribution.probabilities[rare] ≈ tiny
    @test children.distribution.probabilities[3-rare] ≈ tiny
  end

  # Direct rates may have an unrepresentable total or a subnormal scale.
  for rate in (floatmax(Float64),nextfloat(0.))
    rows = Pathogen._SourceLog[nothing=>rate,EpisodeID(1,0)=>rate]
    @test Pathogen._cohort_probabilities(rows,nothing,Pathogen._source_rates) == (0.5,0.5)
    @test Pathogen._cohort_probabilities(rows[1:1],nothing,Pathogen._source_rates) == (1.,0.)
    @test Pathogen._cohort_probabilities(rows[2:2],nothing,Pathogen._source_rates) == (0.,1.)
  end
end

@testset "Compute the mean and distribution from the same source probabilities" begin
  calls = Ref(0)
  function contact(p,pop,i,j,states,k)
    calls[] += 1
    return 1.
  end
  roster = Population(DataFrame(id=1:3))
  graph = DiseaseGraph([:S,:I],[Transition(:acquire,:S,:I;acquisition=true)];infectious=[:I])
  model = EpidemicModel(ILM,graph,roster,[:I,:S,:S],(0.,3.),(acquire=SourceRates(1.,contact),))
  history = History(model,[Event(2,:S=>:I,1.),Event(3,:S=>:I,2.)])
  fit = start!(MersenneTwister(110),MCMC(model);history)
  counts = (IntroductionCount(),ReproductionNumber())
  calls[] = 0
  means = posterior(fit,counts;burnin=0,distribution=false)
  once = calls[]
  calls[] = 0
  complete = posterior(fit,counts;burnin=0)
  @test calls[] == once == 3
  @test all(a.draws.value == b.draws.value for (a,b) in zip(means,complete))
  # The two cases have one and two possible local sources, respectively.
  @test complete[1].distribution.probabilities ≈ [1/3,1/2,1/6]
  @test complete[2].distribution.probabilities ≈ [2/3,1/3]

  # A later cutoff subsumes all earlier ones. Keep the order of
  # answers and exclude empty cohorts without charging another pass.
  early = ReproductionNumber(cutoff=1.)
  late = ReproductionNumber(to=1.)
  absent = ReproductionNumber(from=2.)
  # The cohort can close early while follow-up continues. A cutoff
  # at the end of the study must still include the later child.
  @test only(posterior(fit,early;burnin=0).draws.value) == 0.
  @test only(posterior(fit,late;burnin=0).draws.value) ≈ 1/3
  @test only(posterior(fit,ReproductionNumber(to=1.,cutoff=3.);burnin=0).draws.value) ≈ 1/3
  for qs in ((early,absent,late),(late,early,late),(absent,early,counts...,late))
    separate = map(q -> posterior(fit,q;burnin=0),qs)
    calls[] = 0
    together = posterior(fit,qs;burnin=0)
    @test calls[] == once
    @test all(isequal(a.draws.value,b.draws.value) && isequal(a.distribution,b.distribution)
              for (a,b) in zip(together,separate))
  end
  calls[] = 0
  @test all(x -> ismissing(only(x.draws.value)),posterior(fit,(absent,absent);burnin=0))
  @test calls[] == 0
end

@testset "Follow a second-episode question from a measured plan to one complete outbreak" begin
  result = QuestionExamples.second_episode(; sweeps=16)
  fit = result.fit
  plan = fit.plan
  @test plan.assessment.rounds > 0
  table = only(eachrow(posterior_estimates(fit)))
  rank = only(eachrow(filter(r -> r.source == 2,source_ranking(result))))
  matrix = only(eachrow(filter(r -> r.recipient == 1 && r.source == 2,
                               transmission_probabilities(result))))
  @test only(plan.estimators) === result.estimator === table.estimator === rank.estimator === matrix.estimator
  @test matrix.episode == rank.episode == 2
  @test matrix.occurrence ≈ 1.
  @test matrix.probability ≈ rank.probability ≈ table.estimate ≈ summary(result).estimate
  @test result.draws.sweep == repeat(6:21,2)
  example = only(realizations(MersenneTwister(902),result;n=1))
  @test example.provenance === :retained
  @test example.links == example.state.transmissions
  @test example.answer == !isnothing(last(example.links).source)
end

@testset "Reproduction counts use occurrence IDs across gaps" begin
  pop = Population(DataFrame(id=1:3))
  model = ILM(pop,SI(SourceRates(1.,ones(3,3))); initial=[:I,:S,:S], window=(0.,3.))
  # Only case 2 enters the cohort. It is one of three equiprobable
  # sources for case 3, alongside the entry case and the outside source.
  for id in (4,5,typemax(Int))
    history = History(model,[Event(id,2,:S=>:I,1.), Event(1,3,:S=>:I,2.)])
    fit = start!(MersenneTwister(197),MCMC(model);history)
    result = posterior(fit,ReproductionNumber(to=1.5,estimator=:conditional);burnin=0)
    @test result.distribution.values == [0.,1.]
    @test result.distribution.probabilities ≈ [2/3,1/3]
  end
end
