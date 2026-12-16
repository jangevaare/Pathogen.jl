# Field-data mixing controls

Run from the repository root in a Julia environment with this checkout of
Pathogen and the example input dependencies CSV, DelimitedFiles, and Distances.

```sh
julia --project=benchmark/mixing benchmark/mixing/test_field.jl
```

The fixtures use the row order, reporting windows, priors and rate functions
from the [Hagelloch notebook](../../examples/1861%20Hagelloch%20Measles/1861%20Hagelloch.ipynb)
and [tomato notebook](../../examples/Tomato%20Spotted%20Wilt%20Virus/TSWV.ipynb).
Hagelloch has 188 children and starts everyone susceptible. Its parent
configuration defaults to retaining current parents during the risk and timing
updates, with a conditional redraw afterward. The Oesterle reconstruction
appears in the notebook as a visual comparison and supplies no prior.
Tomato has 520 plants, including 13 initially infectious plants, and
marginalizes parents during the risk and timing updates. It has zero external
hazard. The notebook event settings are 10 batches with σ of 1 for Hagelloch
and 20 batches with σ of 2 for tomato.

The fixture seeds are 4321–4324 for Hagelloch and 5432–5435 for tomato.
`field_start` defaults to the earlier pilot's 2,500 and 1,500 initialization
attempts, respectively. The notebooks used 500 for a smoke test and 100,000
for the full Hagelloch run or 50,000 for the full tomato run. Use the same
attempts and initialized state for each variant in a paired comparison.

## Hagelloch risk coordinates

The natural order is `(ε, κ1, β, κ3, κ4, latency, removal)`. The
`:reference_distance` proposal uses `α = log(κ1) - β * log(d0)`
in the second position and a scaled logit for each remaining coordinate,
including β. The reference `d0 ≈ 109.34464` is the median distance over
unordered child pairs at distinct locations. The original transmission
kernel evaluates `κ1 * d^(-β)` at finite distances and retains the classroom
and household terms. In the new coordinates the spatial contribution is
`exp(α) * (d / d0)^(-β)`.

The inverse is `κ1 = exp(α + β * log(d0))`. If `zβ` is the linked
value of β, then `∂κ1/∂α = κ1` and
`∂κ1/∂zβ = κ1 * log(d0) * ∂β/∂zβ`. This off-diagonal term leaves the
Jacobian triangular. The inverse log determinant is `log(κ1)` plus
the sum of the other inverse-link log derivatives. Both log-scale updates
reject proposals outside the original natural support, which includes the
upper bound of 7 on κ1. The reference-distance update therefore has a
β-dependent upper bound on α. Saved parameter draws and log posteriors
use the natural coordinates.

`:plain_log` uses `log(κ1)` with the same other links and support checks.
`:transformed` uses Pathogen's standard links throughout, which means a
scaled logit for Hagelloch's κ1 and logs for both tomato parameters.
`:raw` uses the default natural-scale covariance, and `:pilot` starts from
the earlier natural-scale pilot standard deviations. All variants accept
`proposal_sd` in their respective coordinates. The transformed updates
default to 0.25 per coordinate.

## Paired comparison

```julia
include("benchmark/mixing/field.jl")
fixture = field_fixture(:hagelloch)
initialized = field_start(fixture, first(fixture.seeds); attempts=500)

plain = field_sampler(fixture, :plain_log)
centered = field_sampler(fixture, :reference_distance)
plain_run = field_run(initialized, plain, 20; warmup=10, adapt_cov=5)
centered_run = field_run(initialized, centered, 20; warmup=10, adapt_cov=5)

alpha = draw -> log(draw.risk_parameters[2]) - draw.risk_parameters[3] * log(fixture.d0)
draws = diagnostic_draws(centered_run.mcmc; burnin=centered_run.warmup,
                         custom=(log_intensity_at_d0=alpha,))
```

Both runs copy the same initialized history, risk values, parents and
advancing RNG. Each appends 10 warmup sweeps and then 20 production sweeps.
The covariance is fit in the proposal's coordinates during warmup and
frozen for production. Set `adapt_cov=0` to hold the supplied pilot
covariance fixed. To compare event or parent strategies, pass the same
`event_times` and `condition_on_network` settings to both samplers.
For separately timed phases, pass the returned `EpidemicSampler` directly
to `iterate!` and use the same cumulative `adapt_until` in both phases.
For diagnostics on production, skip the initial row and warmup, so the
first retained Julia row is `warmup + 2`.

The custom quantity puts the reference-distance intensity alongside the
original risks and external-source count for each retained draw.
