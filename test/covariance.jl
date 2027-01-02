using Statistics: cov

@testset "Running covariance and a checked proposal at the end of warmup" begin
  values = [1.0 3.0; 2.0 5.0; 2.0 5.0; 4.0 9.0; 6.0 13.0]
  initial = [0.4 0.1; 0.1 0.6]
  for offset in (0.0, 1e9)
    samples = values .+ offset
    moments = Pathogen.RunningCovariance(2)
    Pathogen._record_parameters!(moments, samples[1,:])
    @test Pathogen._adapted_covariance(moments, initial, nothing, 0.0) == initial
    for row in eachrow(samples[2:3,:])
      Pathogen._record_parameters!(moments, row)
    end
    resumed = deepcopy(moments)
    for row in eachrow(samples[4:5,:])
      Pathogen._record_parameters!(resumed, row)
    end
    @test moments.n == 3
    @test resumed.n == size(samples, 1)
    @test Pathogen._sample_covariance(resumed) ≈ cov(samples) rtol=1e-7
    proposal = Pathogen._adapted_covariance(resumed, initial, nothing, 0.001)
    @test proposal ≈ (2.38^2 / 2) * cov(samples) + 0.001 * initial rtol=1e-7
    @test isposdef(proposal)
  end
  repeated = Pathogen.RunningCovariance(2)
  for i in 1:8
    Pathogen._record_parameters!(repeated, [1.0, 2.0])
  end
  @test Pathogen._sample_covariance(repeated) == zeros(2,2)
  valid = Pathogen._adapted_covariance(repeated, initial, nothing, 0.01)
  @test valid == 0.01 * initial
  @test Pathogen._adapted_covariance(repeated, initial, valid, 0.0) === valid
  @test occursin("positive definite", repeated.last_failure)
  @test_throws DimensionMismatch Pathogen._record_parameters!(repeated, [1.0])
end

@testset "Only varying continuous parameters enter the covariance" begin
  people = Population(DataFrame(id=[1]))
  model = ILM(people, :SIS, (acquire=0.5, recover=0.5); initial=[:S], window=(0.,1.))
  priors = (fixed=DiscreteNonParametric([0.4],[1.0]), varying=Beta(2,2), code=Bernoulli(0.4))
  records = HistoryObservations(model, nothing)
  problem = InferenceProblem(records; priors=priors, fixed_paths=Dict(1 => Event[]))
  plan = recommend(problem)
  fit = infer(MersenneTwister(927), problem, plan; chains=1, warmup=10, sweeps=24)
  chain = only(fit.markov_chains)
  block = only(values(chain.tuning))
  @test block.names == (:varying,)
  @test block.moments.n == 10
  @test all(d -> d.parameters.fixed == 0.4, chain.draws)
  @test Set(d.parameters.code for d in chain.draws) == Set([0.0, 1.0])
end
