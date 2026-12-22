@testset "One-pass risk groups preserve nothing and use the checkpoint" begin
  rng = StableRNG(638)
  prior = Uniform(.5,1.5)
  priors = RiskPriors{SEIR}([prior],nothing,UnivariateDistribution[],nothing,nothing,nothing)
  p = Pathogen.generate(rng,RiskParameters{SEIR},priors)
  @test p.susceptibility === nothing && p.transmissibility === nothing
  @test p.latency === nothing && p.removal === nothing
  @test isempty(p.infectivity)
  @test Pathogen.logprior(p,priors) == logpdf(prior,p.sparks[1])
  wrong = RiskParameters{SEIR}(nothing,nothing,Float64[],nothing,nothing,nothing)
  @test_throws DimensionMismatch Pathogen.logprior(wrong,priors)

  empty = RiskParameters{SI}(nothing,nothing,nothing,nothing)
  @test Pathogen.generate(rng,RiskParameters{SI},empty,zeros(0,0)) === empty
  @test Pathogen.logprior(empty,RiskPriors{SI}(nothing,nothing,nothing,nothing)) == 0.

  events = Events{SI}([.5])
  initial = RiskParameters{SI}([.8],nothing,nothing,nothing)
  latest = RiskParameters{SI}([1.2],nothing,nothing,nothing)
  pop = Population(DataFrame(id=[1]))
  one_rate(p,pop,i) = 1.0
  risk = RiskFunctions{SI}(one_rate,one_rate,(p,pop,i,j)->1.0,one_rate)
  model = MCMC(EventObservations{SI}(ILM,[.5]),EventExtents{SI}(0.),pop,risk,
               RiskPriors{SI}([prior],nothing,nothing,nothing))
  short = RiskParameters{SI}(Float32[1.],nothing,nothing,nothing)
  sample_risk = (r, logdensity, x) -> [rand(r,prior)]
  imported = MCMC(model)
  start!(rng,imported,EpidemicState(events,nothing,(risk=short,)))
  iterate!(rng,imported,1,.0; risk_update=sample_risk, event_batches=0, progress=false)
  start = first(imported.markov_chains)
  @test eltype(start.current.parameters.risk.sparks) === Float64
  @test start.current.score ≈ replay(imported,start.current)
  @test start.draws[1].parameters.risk.sparks == [1.]
  extra = RiskParameters{SI}([1.,1.],nothing,nothing,nothing)
  incompatible = EpidemicState(events,nothing,(risk=extra,))
  @test_throws DimensionMismatch start!(rng,model,incompatible)
  @test_throws DimensionMismatch replay(model,incompatible)
  @test_throws DimensionMismatch Pathogen.logprior(extra,model.risk_priors)
  absent = RiskParameters{SI}([1.],Float64[],nothing,nothing)
  @test_throws DimensionMismatch replay(model,EpidemicState(events,nothing,(risk=absent,)))
  @test replay(model,EpidemicState(events,nothing,(risk=short,))) ≈ start.draws[1].score
  start!(rng,model,EpidemicState(events,nothing,(risk=initial,)))
  mc = first(model.markov_chains)
  @test mc.current.score ≈ replay(model,mc.current)
  @test_throws ArgumentError start!(rng,model,EpidemicState(Events{SI}([1.]),nothing,(risk=initial,)))
  @test length(model.markov_chains) == 1
  step = Pathogen.HistoryDraw(events,(risk=latest,substitution=nothing),nothing,mc.current.score)
  Pathogen._advance!(mc,step,0)
  a, b = StableRNG(972), StableRNG(972)
  proposal = fill(.01,1,1)
  from_chain = Pathogen.generate(a,RiskParameters{SI},mc,proposal)
  from_state = Pathogen.generate(b,RiskParameters{SI},latest,proposal)
  @test from_chain.sparks == from_state.sparks
  @test mc.risk_parameters[end].sparks == initial.sparks
  @test from_chain.susceptibility === nothing

  # Both analyses agree at this draw. Their support differs at .25.
  wide = MCMC(model;event_observations=EventObservations{SI}(ILM,[1.]),
               event_extents=EventExtents{SI}(1.))
  narrow = MCMC(wide;event_extents=EventExtents{SI}(.5))
  state = EpidemicState(Events{SI}([.75]),nothing,(risk=initial,))
  separate = MarkovChain(rng,wide,state)
  @test replay(narrow,separate.current) ≈ separate.current.score
  @test_throws ArgumentError iterate!(rng,separate,narrow,1,.1;progress=false)
  @test separate.iterations == 0
  start!(rng,narrow,separate.current.state)
  @test length(narrow.markov_chains) == 1
  iterate!(rng,separate,wide,1,.1;progress=false)
  @test separate.iterations == 1

  spark(p,pop,i) = p === nothing ? .4 : error("Expected an absent risk group")
  single(p,pop,i) = 1.0
  pair(p,pop,i,j) = 1.0
  risks = RiskFunctions{SI}(spark,single,pair,single)
  reports = EventObservations{SI}(ILM,[1.])
  fit = MCMC(reports,EventExtents{SI}(0.),pop,risks,
             RiskPriors{SI}(nothing,nothing,nothing,nothing))
  start!(rng,fit;attempts=1,distributed=false,progress=false)
  @test first(fit.markov_chains).current.parameters.risk.sparks === nothing
  @test isfinite(sum(replay(fit,first(fit.markov_chains).current)))
end

struct ParameterSupportTestModel <: Pathogen.NucleicAcidSubstitutionModel
  rate::Float64
end
ParameterSupportTestModel(rates::AbstractVector;safe::Bool=true) =
  ParameterSupportTestModel(first(rates))

@testset "One-pass substitutions with fixed frequencies" begin
  values = [1/16,2/16,5/16,8/16]
  fixed = [DiscreteNonParametric([x],[1.]) for x in values]
  fields = model -> [getproperty(model,k) for k in fieldnames(typeof(model))]
  for (family,nrates) in ((F81,1),(F84,2),(HKY85,2),(TN93,3),(GTR,6))
    priors = UnivariateDistribution[fill(Uniform(.5,1.),nrates); fixed]
    fit = (substitution_model=family,substitution_model_prior=priors)
    sm = Pathogen._prior_substitution(StableRNG(661),fit)
    direct = Pathogen.generate(StableRNG(661),family,priors)
    @test fields(sm) == fields(direct)
    @test Pathogen._substitution_rate_count(family,length(priors)) == nrates
    @test fields(sm)[end-3:end] == values
    @test isfinite(Pathogen.logprior(sm,priors))
    @test Pathogen.generate(StableRNG(661),family,sm,zeros(0,0)) === sm
    covariance = Matrix(Diagonal(fill(1e-5,nrates)))
    next = Pathogen.generate(StableRNG(113),family,sm,covariance)
    @test fields(next)[1:nrates] != fields(sm)[1:nrates]
    @test fields(next)[end-3:end] == fields(sm)[end-3:end]
    @test_throws ArgumentError Pathogen.generate(StableRNG(113),family,sm,
                                               Matrix(Diagonal(fill(1e-5,nrates+4))))
  end

  # Default tuning uses only the one free rate, including after warmup.
  base = compact_clock_fixture()
  phy = MCMC(base.event_observations, base.event_extents, base.population,
             base.starting_states, base.risk_functions, base.risk_priors, F81,
             UnivariateDistribution[Uniform(.5,1.); fixed])
  @test size(Pathogen._initial_Σsm(phy)) == (1,1)
  start!(StableRNG(662), phy; attempts=5, progress=false)
  iterate!(StableRNG(663), phy, 5, 0.1; adapt_cov=2, adapt_until=4,
           split_parameters=true, progress=false)
  chain = first(phy.markov_chains)
  @test all(model -> fields(model)[end-3:end] == values, chain.substitution_model)
  @test all(d -> replay(phy,d) ≈ d.score, chain.draws)

  # A K80 state supplies a second rate that the JC69 fit has no prior for.
  d = chain.current
  wrong = EpidemicState(d.history,d.sources,(risk=d.parameters.risk,substitution=K80(.2,.3)))
  @test_throws ArgumentError replay(base,wrong)
  @test_throws ArgumentError logtarget(base,wrong;integrate_sources=:all)
  @test_throws ArgumentError MarkovChain(StableRNG(12),base,wrong)
  @test_throws DimensionMismatch Pathogen.logprior(wrong.parameters.substitution,
                                                    base.substitution_model_prior)

  invalid = UnivariateDistribution[Uniform(.5,1.),Uniform(0.,.5),fixed[2:end]...]
  fit = (substitution_model=F81,substitution_model_prior=invalid)
  @test_throws ArgumentError Pathogen._prior_substitution(StableRNG(21),fit)
  @test_throws ArgumentError Pathogen.generate(StableRNG(21),F81,invalid)

  priors = UnivariateDistribution[Uniform(.5,1.)]
  custom = Pathogen.generate(StableRNG(21),ParameterSupportTestModel,priors)
  candidate = Pathogen.generate(StableRNG(21),ParameterSupportTestModel,custom,fill(1e-5,1,1))
  @test candidate isa ParameterSupportTestModel
  @test candidate.rate != custom.rate
end
