@testset "Parameter transforms preserve the natural density" begin
  for (prior, x) in ((Exponential(2.0), 1.3), (Uniform(-1.0, 2.0), 0.4),
                     (Normal(), -1.1), (truncated(Normal(), -Inf, 3.0), 1.3))
    z = Pathogen._link(x, prior)
    y, jac = Pathogen._unlink(z, prior)
    @test x ≈ y
    value(u) = first(Pathogen._unlink(u, prior))
    @test exp(jac) ≈ abs((value(z + 1e-5) - value(z - 1e-5)) / 2e-5) rtol=1e-7
  end
  target = ParameterTarget(x -> logpdf(Beta(2, 3), x[1]), [Beta(2, 3)])
  linked = Pathogen._UnconstrainedTarget(target)
  @test linked([0.0]) ≈ target([0.5]) + log(0.25)
  @test linked([1000.0]) == linked([-1000.0]) == -Inf
  @test_throws ArgumentError Pathogen._link(0.0, target.priors[1])
  @test_throws DimensionMismatch target(Float64[])
  @test_throws ArgumentError SliceUpdate(0.0)
  @test_throws ArgumentError SliceUpdate([1.0, -1.0])
  @test_throws ArgumentError SliceUpdate(; max_steps=0)
  for (kernel, sd) in ((AdaptiveMH(), 0.28), (TransformedMH(), 1.3))
    rng = StableRNG(254)
    x = [0.5]
    total = 0.0
    for i in 1:6000
      move = parameter_step(rng, kernel, target, x, nothing;
                            covariance=fill(sd^2, 1, 1), iteration=i, adapt_until=0)
      x = move.parameters
      i > 1000 && (total += x[1])
    end
    @test abs(total / 5000 - 0.4) < 0.025
  end
end

@testset "Invalid current scores and unbounded prior variance" begin
  for value in (NaN, -Inf), kernel in (AdaptiveMH(), TransformedMH())
    target = ParameterTarget(x -> value, [Uniform()])
    @test_throws ArgumentError parameter_step(StableRNG(1), kernel, target, [0.5], nothing;
                                              covariance=fill(0.1,1,1), iteration=1, adapt_until=0)
  end
  @test_throws ArgumentError Pathogen._initial_covariance(AdaptiveMH(), [TDist(1.5)])
  @test Pathogen._initial_covariance(AdaptiveMH(fill(0.5,1,1)), [TDist(1.5)]) == fill(0.5,1,1)
end
