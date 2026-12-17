# Source probabilities with and without sequence evidence

Run [this check](compact_sources.jl) from the package root after preparing
the examples environment. It writes CSVs and trace plots to the specified
directory. For a short execution check set `PATHOGEN_PILOT=true`.

```sh
julia --project=examples -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GKSwstype=100 \
  julia --project=examples benchmark/compact_sources.jl /tmp/pathogen-compact
```

## The same two reported cases

In this three-person SI model, A is infectious at entry. B and C start
susceptible and report at 1 and 3. The one-pass bound on each delay is
one time unit. B acquires at *u* in [0, 1] and C at *v* in [2, 3].
The rate from A to B is 1. A contributes 1 − θ to C and B contributes θ
once infectious. There is no external pressure. The prior on θ is
uniform from 0.05 to 0.95.

The first-event probability for B is `1 / (2 - θ)`. C then faces total
hazard 1, so the epidemic density is `exp(u-v) / (2 - θ)`. The conventional
fit integrates out the source of C. In a TN fit, multiply this density by
θ for B or by 1 − θ for A. With no additional evidence the posterior
mean of θ is the probability that B infected C. The reference for both
is **0.546134**.

## Two samples change the source calculation

For PhyloILM, B and C each have the same four synthetic symbols. A has
no sample. The JC69 parameter λ has a uniform prior from 0.04 to 0.40.
With off-diagonal rates λ/4, the probability of the same specified symbol
at both tips of a stationary tree, for tip-to-tip distance *d*, is
`(1 + 3 exp(-λd)) / 16`. Raise this to the fourth power for the four
independent sites.

If B infects C, B is sampled at time 1 before transmitting. The distance
between samples is 2. If A infects both, the paths diverge at *u*, giving
distance `4 - 2u`. The two assignments now have different sequence
likelihoods. The posterior mean of θ is **0.566205** and the probability
that B infected C is **0.620308**. Drawing the parent from the rate
fractions alone would miss this difference.

The reference integrates the two functions `θ / (2 - θ)` and
`(1 - θ) / (2 - θ)` and their first moments analytically. It integrates
over *u* and λ using Simpson's rule. Doubling the number of intervals per
dimension from 256 to 512 changes all means by less than 10⁻⁹. The
conditional density of *v* is proportional to `exp(-v)` in every case.
Its mean is `3 - 1 / (exp(1) - 1)`. These calculations use no generated
tree or sampler score. At initialization and at intervals of 100 sweeps
the script checks every log term against the formulas above, and the
total against the saved posterior. It also checks that conventional
reconstruction gives the mean source probability.

## How the comparison runs

The four initialization streams use seeds 9301–9304 and one attempt each.
The initial times of B range from 0.146 to 0.974. For PhyloILM, λ starts
between 0.077 and 0.374 and the starting parents of C include both A
and B. Each chain runs 1,000 warmup sweeps followed by 40,000 production
sweeps. The two date proposals use separate batches and standard
deviation 0.36. The risk and substitution proposals use fixed standard
deviations 0.24 and 0.085 where applicable.

| Workflow | Treatment of parameters, dates and sources |
| --- | --- |
| Conventional | Marginal fit, then reconstruction from the saved parameters and dates. |
| TN | Update conditional on the current network, then refresh sources. |
| Genetic joint | Propose risk and substitution parameters together. Update dates and a sampled source separately. |
| Genetic split | Separate substitutions and risk parameters. Use the same date and source schedule as in the joint fit. |
| Genetic slice | Use the notebook's slice update for risk with width 0.4, a separate substitution update and coupled date and source proposals. |

The last workflow changes both the risk transition and the source update.
Any difference in efficiency there reflects the whole sweep. Compare
workflows only within the same observation model.
