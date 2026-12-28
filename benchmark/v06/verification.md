# Reviewing the 0.6 analysis

The scientific reference is the study at `5863a8a`. The package now binds
evidence before planning and stores a complete history in each draw.
These checks compare scientific quantities across that change.

| Study | Independent reference | Check in the new implementation |
| --- | --- | --- |
| One negative test | Ever infected 5/17, infectious at the visit 2/17 | The conditional estimate integrates over earlier infections and recoveries. See `test/conditional_status.jl` and the first worked calculation. |
| A's two negative tests and B's known acquisition | 52.3070% ever infected and 27.9601% infectious at the last visit | The conditional answers agree with a separate transition matrix in `test/interaction_oracle.jl`. |
| A infected B | 13.5538% | 13.1417% with a Monte Carlo standard error of 0.4151 percentage points in the four-chain run below. |
| B infected A, given A had a first episode | 37.5494% | 38.3698% with a Monte Carlo standard error of 0.5834 percentage points. |
| A had a first episode and B caused it | 19.6410% | 19.8650% across all retained histories. |
| Number of tested household members who acquired infection | 46.125% neither, 29.634% one, 24.241% both | `test/household_reference.jl` propagates 36 states and integrates both Gamma priors. Both acquired infection with probability 0.242414. Multiplying the two marginal risks would give 0.152102. |
| Two independent possible introductions | Probabilities 0.25, 0.50, 0.25 for zero, one and two | `test/posterior.jl` verifies the distribution and its mean separately. |
| Very unlikely route | Log probability −800 | Conditional results remain defined on the log scale. |
| A infects B and becomes infected again | The two episodes of A have different identifiers | `test/posterior.jl` follows both dates and origins through a saved example. |

The earlier four-chain example used Julia 1.10.14, a static recommendation,
MersenneTwister seed 53, 250 warmup sweeps and 10,000 production sweeps
per chain. The two conditional source estimates had about 4,083 and
6,163 effective draws. These are computational checks of a specified
model. They do not validate the assumptions for a field investigation.

Run `julia --project benchmark/v06/recovery.jl` for the independent-seed
check. The script sets a five-standard-error limit and checks effective
sample size and chain agreement. [The measurement protocol](README.md)
covers first use, timing, allocation, history size, pilot costs and
precision. The ordinary tests do not depend on hardware speed.

## Independent recovery with measured plans

On Julia 1.10.14, planning seeds 52, 152 and 252 each prepared four
chains. Each comparison used four refinements, 64 warmup sweeps and
128 measured sweeps with eight batches. Production used the next seed,
250 warmup sweeps and 10,000 retained sweeps per chain. All 27 checks
passed. Each estimate had over 400 effective draws, split R-hat below
1.05 and an error below five Monte Carlo standard errors. These are
checks on the example and the simulation, not clinical evidence.

| Production seed | A infected B | B infected A given A's first episode | A acquired at least once |
|---|---:|---:|---:|
| Independent calculation | 0.135538 | 0.375494 | 0.523070 |
| 53 | 0.133183 | 0.376732 | 0.520175 |
| 153 | 0.136467 | 0.373037 | 0.518850 |
| 253 | 0.132550 | 0.378361 | 0.520050 |

The source answers use the planned estimator. The occurrence check
explicitly counts histories to test recovery even if the planner can
integrate that probability exactly. The two-person calculation gives
0.196410 for the joint probability that A had a first episode and B
caused it. In the separate household calculation, both tested people
acquired infection with probability 0.242414. The dependence between
them explains why multiplying the marginals gives only 0.152102.

See [the date experiment](date_scans.md) for the effect of visiting
groups of dates in a shuffled order at equal proposal counts, and
[the allocation comparison](results.md) for costs per sweep.

## What to inspect

- Compare a fresh score with a local update in `test/edit_scores.jl`,
  `test/incremental.jl`, `test/genetic_cache.jl` and `test/target.jl`.
  Source assignment and sequence power are separate contributions.
- Check starts, incomplete comparisons and continuation in
  `test/pilot_budget.jl`, `test/shared_chains.jl` and `test/covariance.jl`.
  The starting state has sweep number zero. Thinning preserves the original clock.
- Inspect the package manifest with `Pkg.status(; mode=Pkg.PKGMODE_MANIFEST)`.
  OnlineStats and OnlineStatsBase have been removed. The phylogenetic tree
  dependency can bring RecipesBase into the manifest transitively.
- Run `python docs/notebooks.py --check` before execution. Each teaching
  notebook has a plain Julia source. The short runs retain their seeds and
  omit saved output in the repository.

## Teaching inventory

| Material at the reference commit | Decision and replacement |
| --- | --- |
| Seven notebooks | Replace each in place. SIS uses the two-person example. Progression covers ascertainment. Attribution compares two orders. SIR compares the recommended analysis with a slice update. Phylogenetics compares a recommended MCMC fit with independently weighted particles. Hagelloch and the greenhouse use explicit case bounds with the original data. |
| 30 interactive lessons | Retain all. Test every section of the single-file atlas with networking disabled. |
| 60 compatible planner choices and four incompatible choices | Retain all. The four total-rate studies cannot identify an individual source. `Plans.choices()` tests the refusal before building the 60 supported entries. |
| 14 move illustrations | Retain all. Simulate each selected change from a common history, then recompute its score. A deliberately impossible link illustrates rejection. Chosen examples cannot measure acceptance frequency. |
| Stored output, plot-specific helper scripts and old chain files | Retire. Recompute results from records and the applicable project environment. |

## Longer runs of the teaching examples

### Earlier runs with fixed schedules

A script called the functions behind the notebooks with
`PATHOGEN_FULL_RUN=true` on Linux x86-64. Julia 1.13.5 ran with one
Julia thread and one BLAS thread. The documentation environment used
DataFrames 1.8.3, Distributions 0.25.137, PhyloModels 0.4.1, PhyloTrees
0.12.1, SliceSampling 0.7.12 and StableRNGs 1.1.0. The [lesson sources](../../docs/lessons)
show the calls. The [data catalogue](../../docs/src/datasets.md) explains
the study-specific assumptions and the origin of the bundled records.

The table gives the mean for the named question. Monte Carlo standard
error (MCSE) describes simulation noise in that mean. Split R-hat compares
variation within and between chain segments. A large value is a reason
to withhold the estimate, even when the run has produced many rows.
The separate three-seed recovery study uses a different warmup and checks against
independent answers.

| Question | Seed | Mean | MCSE | Effective draws | Split R-hat |
| --- | ---: | ---: | ---: | ---: | ---: |
| Did B infect A, given A had a first episode? | 53 | 0.37674 | 0.00517 | 7,629 | 1.0000 |
| Did A infect B in the unordered pair? | 671 | 0.48988 | 0.00243 | 41,613 | 1.0000 |
| Did person 2 infect person 3 in the slice example? | 72 | 0.50000 | constant | — | — |
| What was the reporting probability for a severe case? | 204 | 0.90070 | 0.00041 | 5,216 | one chain |
| Hagelloch household coefficient | 4321 | 0.14384 | 0.02142 | 5.2 | 2.0095 |
| Hagelloch classroom coefficient | 4321 | 0.02429 | 0.00176 | 7.6 | 1.3641 |
| Greenhouse distance exponent | 621 | 2.55953 | 0.22623 | 3.6 | 3.6603 |
| Greenhouse contact scale | 621 | 0.00274 | 0.00010 | 6.2 | 1.5957 |

**Withhold the school and greenhouse estimates.** The four chains disagree
for both the 188 children and the 520 plants. For Hagelloch, inspect how
the household, classroom and distance terms move together. For the
greenhouse, examine the distance exponent and the contact scale together.
In both studies, inspect the dates as well. Changing only one date in a
large roster can leave much of the initial history in place. Check
agreement on independent runs before interpreting any coefficients.

The recurrent, school and greenhouse examples use four chains, each with
2,500 warmup sweeps and 10,000 retained sweeps. Seeds refer to
`MersenneTwister` unless specified otherwise. In the recurrent example
51 drives simulation, 52 is reserved for planning, 53 drives inference and
54 selects illustrations. A first episode occurred in 21,396 of the
40,000 draws. The joint probability of that episode and B as its source
was 0.20152.

The attribution example keeps 10,000 sweeps from each of four chains
starting in opposite orders. The exact probability is 0.495. Negative
correlation can give an estimated effective sample size above the row count.
The slice example drops the first 2,500 of 10,000 sweeps from one chain.
The two eligible sources contribute equal rates in every draw. The
progression example summarizes the reporting probability over 10,000
sweeps of a single chain. Its separate illustration of the second half of
that chain uses fewer draws.

The matching-specimen example used `StableRNG(524)` with 4,096 particles.
The probability of A infecting B was 0.13046. There were 4,092.7 effective
particles and 1,740.0 effective ancestral lineages. This one population
cannot estimate variability across independent runs.
