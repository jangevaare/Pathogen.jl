using Test, Random, Pathogen
import AbstractMCMC, LogDensityProblems, SliceSampling

@testset "Stepping-out slice on a changing conditional" begin
  rng = MersenneTwister(413)
  kernel = SliceUpdate([1.0])
  x = [0.5]
  for prior in (Beta(2, 5), Beta(5, 2))
    target = ParameterTarget(x -> logpdf(prior, x[1]), [prior])
    @test LogDensityProblems.dimension(target) == 1
    @test LogDensityProblems.logdensity(target, x) == target(x)
    @test LogDensityProblems.capabilities(target) == LogDensityProblems.LogDensityOrder{0}()
    total = 0.0
    valid_steps = true
    for i in 1:2500
      move = parameter_step(rng, kernel, target, x, nothing;
                            covariance=nothing, iteration=i, adapt_until=0)
      valid_steps &= move.info.slice_proposals > 0 && move.accepted === nothing
      x = move.parameters
      total += x[1]
    end
    @test valid_steps
    @test abs(total / 2500 - mean(prior)) < 0.02
  end
end

@testset "Count stepping-out probes and reject an invalid starting score" begin
  rng = MersenneTwister(28)
  calls = Ref(0)
  prior = Normal()
  target = ParameterTarget(x -> (calls[] += 1; logpdf(prior, x[1])), [prior])
  step = parameter_step(rng, SliceUpdate(0.002), target, [0.3], nothing;
                        covariance=nothing, iteration=1, adapt_until=0)
  @test step.info.target_calls == calls[]
  @test step.info.slice_proposals < calls[]
  @test 0 < step.info.slice_expansions < step.info.slice_proposals
  for invalid in (-Inf, NaN)
    bad = ParameterTarget(_ -> invalid, [prior])
    @test_throws ArgumentError parameter_step(rng, SliceUpdate(), bad, [0.0], nothing;
                                              covariance=nothing, iteration=1, adapt_until=0)
  end
end
