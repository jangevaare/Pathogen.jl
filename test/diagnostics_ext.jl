using Test, Pathogen
using Statistics: quantile
import MCMCDiagnosticTools
import FFTW

@testset "Optional diagnostic table" begin
  n = 560
  full = [sweep / n + 2 * chain for sweep in 1:n, chain in 1:2]
  basic = (names=["slow", "constant", "partial", "absent"],
           roles=[:sampled, :structural, :prior_only, :initial], chains=[1, 2],
           sweeps=[1:n, 1:n],
           values=[hcat(full[:, chain], fill(3.0, n), [missing; full[2:end, chain]],
                        fill(missing, n)) for chain in 1:2])
  table = diagnostics(basic)
  expected = MCMCDiagnosticTools.ess_rhat(full; kind=:rank, maxlag=n ÷ 2 - 1)
  @test table.quantity == basic.names
  @test table.role == basic.roles
  @test table.draws == fill(2n, 4)
  @test table.status[2:4] == [:constant, :partial_missing, :all_missing]
  @test table.rhat[1] ≈ expected.rhat
  @test table.ess_bulk[1] ≈ expected.ess
  @test table.ess_tail[1] ≈ MCMCDiagnosticTools.ess(full; kind=:tail, maxlag=n ÷ 2 - 1)
  @test table.mcse_mean[1] ≈ MCMCDiagnosticTools.mcse(full; maxlag=n ÷ 2 - 1)
  @test table.ess_bulk[1] < MCMCDiagnosticTools.ess(full)
  @test table.q025[1] ≈ quantile(vec(full), 0.025)
  @test table.mean[2] == 3.0
  @test table.finite_draws[3] == 2n - 2
  @test all(ismissing, table.rhat[2:4])

  single = merge(basic, (chains=[1], sweeps=[1:n], values=basic.values[1:1]))
  single_table = diagnostics(single)
  @test single_table.status[1] == :single_chain
  @test ismissing(single_table.rhat[1])
  @test isfinite(single_table.ess_bulk[1])

  unequal = merge(basic, (sweeps=[1:n, 1:(n - 1)],
                          values=[basic.values[1], basic.values[2][1:(n - 1), :]]))
  unequal_table = diagnostics(unequal)
  @test unequal_table.status[1] == :unequal_lengths
  @test unequal_table.draws[1] == 2n - 1
  @test ismissing(unequal_table.ess_bulk[1])

  short = merge(basic, (sweeps=[1:9, 1:9], values=[m[1:9, :] for m in basic.values]))
  @test diagnostics(short).status[1] == :too_short
  @test isfinite(diagnostics(basic; maxlag=Int32(50)).ess_bulk[1])
  @test_throws ArgumentError diagnostics(basic; maxlag=0)

  stuck = (names=["fixed parent"], roles=[:sampled], chains=[1, 2],
           sweeps=[1:12, 1:12], values=[zeros(12, 1), ones(12, 1)])
  stuck_table = diagnostics(stuck)
  @test stuck_table.status[1] == :disagreeing_constants
  @test stuck_table.mean[1] == 0.5
  @test ismissing(stuck_table.ess_bulk[1])
  @test stuck_table.change_fraction[1] == 0
  @test stuck_table.unchanged_chains[1] == 2
  rare = deepcopy(stuck)
  rare.values[1][end,1] = 1.0
  @test diagnostics(rare).unchanged_chains[1] == 1
  @test diagnostics(rare).change_fraction[1] ≈ 1/22
  @test ismissing(table.change_fraction[3])
  @test table.change_fraction[1] == 1
  @test_throws DimensionMismatch diagnostics(merge(basic, (sweeps=[1:4,1:5],)))
  # Both tail indicators have constant splits in this deliberately slow example.
  fft_table = diagnostics(basic; autocov_method=MCMCDiagnosticTools.FFTAutocovMethod())
  @test fft_table.ess_tail[1] ≈ table.ess_tail[1]
  @test fft_table.ess_bulk[1] ≈ table.ess_bulk[1]
end
