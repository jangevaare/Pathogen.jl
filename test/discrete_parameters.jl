@testset "One-pass fixed and discrete risk priors" begin
  rng = StableRNG(683)
  pop = Population(DataFrame(id=[1]))
  unit(p,pop,i) = 1.0
  risk = RiskFunctions{SI}((p,pop,i) -> sum(p),unit,(p,pop,i,j) -> 0.0,unit)
  obs = EventObservations{SI}(ILM,[1.0])
  fixed = DiscreteNonParametric([0.4],[1.0])
  varying = Uniform(0.7,1.3)
  priors = RiskPriors{SI}([fixed,varying],nothing,UnivariateDistribution[],nothing)
  fit = MCMC(obs,EventExtents{SI}(0.0),pop,risk,priors)
  start!(rng,fit;attempts=2,progress=false)
  mc = first(fit.markov_chains)
  covariance = [0.0 0.0; 0.0 0.002]
  schedule = Schedule(0.1;risk_covariance=covariance,event_batches=0)
  # An older checkpoint may have cached a covariance on all coordinates.
  mc.tuning.adapted_Σrp = Matrix{Float64}(I,2,2)
  iterate!(rng,fit,20,schedule;adapt_cov=2,adapt_until=12,progress=false)
  @test all(d -> d.parameters.risk.sparks[1] == 0.4, mc.draws)
  @test length(unique([d.parameters.risk.sparks[2] for d in mc.draws])) > 1
  @test all(d -> replay(fit,d) ≈ d.score, mc.draws)
  @test mc.adapted_Σrp !== nothing && all(iszero,mc.adapted_Σrp[1,:]) && mc.adapted_Σrp[2,2] > 0
  @test_throws ArgumentError iterate!(rng,fit,1,zeros(2,2),0.1;progress=false)
  @test_throws ArgumentError iterate!(rng,mc,fit,1,Matrix{Float64}(I,2,2),0.1;progress=false)
  @test_throws ArgumentError Schedule(0.1;risk_covariance=[0.0 0.001; 0.001 0.002])
  @test mc.iterations == 20

  discrete = DiscreteNonParametric([0.4,0.6],[0.5,0.5])
  mixed = MCMC(fit;risk_priors=RiskPriors{SI}([discrete,varying],nothing,UnivariateDistribution[],nothing))
  start!(rng,mixed;attempts=2,progress=false)
  chain = first(mixed.markov_chains)
  @test_throws ArgumentError iterate!(rng,mixed,1,0.1;progress=false)
  @test_throws ArgumentError iterate!(rng,mixed,1,Matrix{Float64}(I,2,2),0.1;progress=false)
  @test_throws ArgumentError Pathogen.update!(rng,chain,mixed,covariance,0.1)
  @test chain.iterations == 0
  start = chain.current.parameters.risk.sparks[1]
  function flip(rng, logdensity, x)
    proposal = [x[1] == 0.4 ? 0.6 : 0.4, x[2]]
    return log(rand(rng)) <= logdensity(proposal) - logdensity(x) ? proposal : x
  end
  iterate!(rng,mixed,1,0.1;risk_update=flip,event_batches=0,progress=false)
  @test chain.current.parameters.risk.sparks[1] != start
  @test chain.current.score ≈ replay(mixed,chain.current)
end

@testset "Fixed substitution rates in one-pass inference" begin
  rng = StableRNG(684)
  base = compact_clock_fixture()
  fixed = DiscreteNonParametric([0.75],[1.0])
  frequencies = [DiscreteNonParametric([x],[1.0]) for x in (1/16,2/16,5/16,8/16)]
  fit = MCMC(base.event_observations,base.event_extents,base.population,
             base.starting_states,base.risk_functions,base.risk_priors,HKY85,
             UnivariateDistribution[fixed; Uniform(0.5,1.0); frequencies])
  covariance = Pathogen._initial_Σsm(fit)
  @test size(covariance) == (2,2) && all(iszero,covariance[1,:]) && covariance[2,2] > 0
  sm = Pathogen.generate(rng,HKY85,fit.substitution_model_prior)
  proposed = Pathogen.generate(rng,HKY85,sm,covariance)
  fields(mod) = [getfield(mod,i) for i in 1:fieldcount(typeof(mod))]
  @test fields(proposed)[[1,3,4,5,6]] == fields(sm)[[1,3,4,5,6]]
  @test fields(proposed)[2] != fields(sm)[2]

  start!(rng,fit;attempts=5,progress=false)
  trial = tune_sampler(rng,fit,ParameterValue(first(propertynames(sm)));
                       strategies=(:course,),warmup=4,sweeps=6,batches=2)
  @test all(iszero,trial.plan.moves[2][1,:]) && trial.plan.moves[2][2,2] > 0
  iterate!(rng,fit,3,trial.plan;progress=false)
  @test all(d -> replay(fit,d) ≈ d.score, first(fit.markov_chains).draws)

  all_fixed = MCMC(base;substitution_model_prior=UnivariateDistribution[fixed])
  particles = annealed_smc(rng,all_fixed;particles=8,sweeps=1,powers=(0.0,1.0))
  @test all(d -> d.parameters.substitution.λ == 0.75, particles.draws)
  discrete = DiscreteNonParametric([0.5,0.75],[0.5,0.5])
  variable = MCMC(base;substitution_model_prior=UnivariateDistribution[discrete])
  @test_throws ArgumentError annealed_smc(rng,variable;particles=8,sweeps=1,powers=(0.0,1.0))
  importance = annealed_smc(rng,variable;particles=8,sweeps=0,powers=(0.0,1.0))
  @test isfinite(importance.log_normalizer)
  @test all(d -> replay(variable,d) ≈ d.score, importance.draws)
end
