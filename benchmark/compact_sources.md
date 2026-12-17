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

## Measured results

The run used revision `d11bcd897bb5902b0bce3a38b02bb3320697337c`,
Julia 1.13.5 and MCMCDiagnosticTools 0.3.20 on one logical CPU of the
same [benchmark machine](validation.md). See the [revision table](validation.md#matching-benchmark-revisions)
for the corresponding commit on this branch. The dry run includes compilation
and 20 sweeps per chain. It also exercises extraction before timing.
All workflows use one process. Later dry runs reuse compiled methods.
The production time covers all four chains. Extraction includes the
numeric summaries and either retrospective source reconstruction or
reading the saved edges. The fitted objects include the initial rows
and warmup. Times are seconds and sizes are decimal MB.

| Workflow | Dry run | Setup | Warmup | Production | Extraction | Fit MB | Matched sweeps per chain |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Conventional | 4.582 | 0.00027 | 0.034 | 1.568 | 0.656 | 37.7 | 40,000 |
| TN | 2.902 | 0.00025 | 0.064 | 3.102 | 0.107 | 87.4 | 27,713 |
| Genetic joint | 5.186 | 0.00051 | 0.426 | 18.599 | 0.147 | 83.8 | 40,000 |
| Genetic split | 0.060 | 0.00032 | 0.472 | 21.532 | 0.168 | 89.0 | 34,554 |
| Genetic slice | 0.906 | 0.00033 | 0.603 | 26.931 | 0.188 | 98.2 | 27,650 |

The table below uses a prefix of each chain, based on its average cost
per sweep including extraction. The common budgets are 2.224 s for the
epidemic fits and 18.746 s for the genetic fits. A dash means the upper
quantile indicator was constant and tail ESS is undefined. MCSE denotes
the Monte Carlo standard error of the mean. ESS/s uses bulk ESS.

| Workflow | Quantity | Reference | Estimate | MCSE | R̂ | Bulk ESS | Tail ESS | ESS/s |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Conventional | Risk share | 0.546134 | 0.544319 | 0.001832 | 1.00016 | 20,448 | 39,243 | 9,196 |
| Conventional | Time of B | 0.581977 | 0.579961 | 0.001448 | 1.00006 | 37,742 | 57,319 | 16,973 |
| Conventional | Time of C | 2.418023 | 2.418275 | 0.001455 | 1.00002 | 37,648 | 59,282 | 16,931 |
| Conventional | B infected C | 0.546134 | 0.544319 | 0.001832 | 1.00016 | 20,448 | 39,243 | 9,196 |
| TN | Risk share | 0.546134 | 0.545021 | 0.002646 | 1.00033 | 9,999 | 20,121 | 4,497 |
| TN | Time of B | 0.581977 | 0.581152 | 0.001740 | 1.00019 | 26,171 | 39,176 | 11,770 |
| TN | Time of C | 2.418023 | 2.416337 | 0.001759 | 1.00023 | 25,628 | 40,835 | 11,526 |
| TN | B infected C | 0.546134 | 0.541776 | 0.003168 | 1.00014 | 24,743 | — | 11,127 |
| Genetic joint | Risk share | 0.566205 | 0.562998 | 0.002614 | 1.00085 | 9,938 | 19,748 | 530 |
| Genetic joint | Time of B | 0.603475 | 0.604106 | 0.001493 | 1.00015 | 34,577 | 52,914 | 1,844 |
| Genetic joint | Time of C | 2.418023 | 2.418399 | 0.001442 | 1.00008 | 38,130 | 57,280 | 2,034 |
| Genetic joint | Substitution rate | 0.160525 | 0.161429 | 0.000943 | 1.00020 | 10,466 | 20,492 | 558 |
| Genetic joint | B infected C | 0.620308 | 0.616906 | 0.003730 | 1.00046 | 16,983 | — | 906 |
| Genetic split | Risk share | 0.566205 | 0.563686 | 0.002418 | 1.00028 | 11,543 | 25,503 | 616 |
| Genetic split | Time of B | 0.603475 | 0.602229 | 0.001622 | 1.00008 | 29,610 | 46,637 | 1,580 |
| Genetic split | Time of C | 2.418023 | 2.416447 | 0.001585 | 1.00005 | 31,842 | 50,579 | 1,699 |
| Genetic split | Substitution rate | 0.160525 | 0.160367 | 0.000863 | 1.00035 | 12,619 | 24,438 | 673 |
| Genetic split | B infected C | 0.620308 | 0.617476 | 0.003706 | 1.00014 | 17,198 | — | 917 |
| Genetic slice | Risk share | 0.566205 | 0.565487 | 0.001329 | 1.00015 | 38,475 | 76,358 | 2,052 |
| Genetic slice | Time of B | 0.603475 | 0.603933 | 0.001804 | 1.00005 | 23,569 | 37,376 | 1,257 |
| Genetic slice | Time of C | 2.418023 | 2.417587 | 0.001787 | 1.00019 | 24,707 | 39,101 | 1,318 |
| Genetic slice | Substitution rate | 0.160525 | 0.160104 | 0.000977 | 1.00026 | 9,955 | 19,244 | 531 |
| Genetic slice | B infected C | 0.620308 | 0.621239 | 0.002419 | 1.00019 | 40,203 | — | 2,145 |

The largest absolute difference from a reference over both the full
runs and the matched prefixes was 1.74 MCSEs. The maximum R̂ was 1.00085
and the smallest bulk ESS was 9,938. In the block-mean traces, all four
chains crossed the reference lines repeatedly. The conventional risk
share and reconstructed link traces coincide because their values are
identical on every draw. The sampled parent indicators vary more from
block to block.

For this population and time budget, the genetic slice workflow gave
the smallest MCSE for the source probability. The joint workflow gave
the smallest MCSE for both dates. Each workflow targets the same genetic
posterior, and their relative precision can change with the data and
proposal settings.
