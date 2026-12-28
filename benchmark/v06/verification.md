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

### Measured plans and production checks

**Keep the school and greenhouse coefficients out of substantive conclusions.**
Better coverage of uncertain dates during the pilot did not establish
agreement between chains. Even the largest effective sample size among
the four comparisons below is too small to support interpretation.

These are the results of [the full study run at 8e36608](https://github.com/jangevaare/Pathogen.jl/actions/runs/52214511288).
Each primary fit prepared four starts, requested four refinements and
compared complete rounds after 64 warmup sweeps. All finished 128 rounds
with eight batches. Each production chain ran 2,500 warmup sweeps and
retained 10,000 subsequent draws. A pilot can rank different schedules,
assess a single schedule, or keep the original one when it cannot compare
them reliably. The timing contest can produce different decisions on a
second run. Each job archived the exact plans and production streams.

| Study | Planning and production seeds | Schedule used | What the pilot established |
|---|---|---|---|
| Recurrent infection | 52, 53 | Conditional paths | Ranked. Integrated status and sources. Used saved dates. |
| Reporting | 205, 206 fixed and 207, 208 uncertain | Conditional paths in both fits | Inconclusive for both. The custom count varied but the pilot could not establish occurrence precision. |
| Unordered dates | 670, 671 without saved links and 672, 673 with links | Exchange | Assessed one distinct schedule in each model. Averaged possible parents in ILM and counted retained links in TNILM. |
| SIR | 71, 72 | Focused date updates | Ranked. Used the saved values of both rates and the assigned source. |
| Matching specimens | 520, 521 | Conditional paths | Ranked. Used the saved statuses and sources. |
| Hagelloch, 188 children | 4320, 4321 | One date at a time | Inconclusive across three schedules. |
| Greenhouse, 520 plants | 620, 621 | One date at a time | Inconclusive across three schedules. |

The reporting simulation used seed 204. The recurrent illustration used
51 for simulated data and 54 to choose histories. The SIR slice comparison
used 73. The specimen analysis used StableRNGs. The other primary fits
used MersenneTwister.

| Answer | Estimate | Monte Carlo error | Effective draws | Split R-hat |
|---|---:|---:|---:|---:|
| A infected B | 0.13337 | 0.00448 | 3,546 | 1.00060 |
| B infected A given A's first episode | 0.37310 | 0.00605 | 5,797 | 1.00047 |
| Severe illnesses, fixed reporting probability | 7.331 | 0.029 | 4,478 | 1.00077 |
| Severe illnesses, estimated reporting probability | 7.329 | 0.034 | 3,032 | 1.00075 |
| Reporting probability for severe illness | 0.90019 | 0.00034 | 7,871 | 1.00055 |
| A infected B, unordered dates with links | 0.49480 | 0.00307 | 26,439 | 1.00000 |
| A infected B, unordered dates without links | 0.49577 | 0.00203 | 59,425 | 0.99996 |
| SIR contact rate | 0.67482 | 0.00883 | 2,038 | 1.00111 |
| SIR recovery rate | 0.41146 | 0.00271 | 5,755 | 1.00011 |
| SIR person 2 infected person 3 | 0.49510 | 0.00292 | 29,392 | 1.00001 |
| A infected B given matching specimens | 0.12533 | 0.00563 | 3,459 | 1.00068 |

For recurrent infection, conditioning on the records gave 0.523070 for
ever infected and 0.279601 for infectious at follow-up. Those calculations
do not depend on the sampled histories. The **fraction of sampled paths**
with a first episode was 0.5164. Multiplying that fraction by 0.373096
gives the estimated joint probability 0.192667. Mixing the exact occurrence
with this sampled conditional estimate would change the estimator.

In the sequence comparison, each independently initialized particle
population used 4,096 particles, seed 524 and two rejuvenation sweeps.
A separate pilot used 525. In order, the schedules were conditional
paths (inconclusive), forward paths (ranked) and forward paths (ranked).
The posterior MCMC fit was never used as the initial particle pool.
A common random seed across the three observation scenarios is useful
for comparison. Repeat the entire particle analysis with independent
seeds before quoting a simulation error.

| Specimens | Exact chance of C → A → B | Particle estimate | Effective particles | Effective lineages |
|---|---:|---:|---:|---:|
| One | 0.06777 | 0.06373 | 2,274 | 2,274 |
| Matching | 0.09716 | 0.09229 | 4,096 | 1,684 |
| Different | 0.03719 | 0.03608 | 4,089 | 1,729 |

#### Why the large studies still need work

| Coefficient | Earlier effective draws | New effective draws | Earlier split R-hat | New split R-hat | New Monte Carlo error |
|---|---:|---:|---:|---:|---:|
| Hagelloch household | 5.2 | 3.47 | 2.0095 | 2.96316 | 0.03822 |
| Hagelloch classroom | 7.6 | 40.54 | 1.3641 | 1.11543 | 0.00062 |
| Greenhouse distance exponent | 3.6 | 53.54 | 3.6603 | 1.18729 | 0.01867 |
| Greenhouse contact scale | 6.2 | 40.26 | 1.5957 | 1.13770 | 0.0000364 |

In Hagelloch, the pilot covered 564 free dates per chain. The fractions
never attempted were 79.65%, 0.27% and zero for one date, a batch of 24
and a shuffled pass respectively. The full pass made 288,768 proposals
and changed 56,107 dates across the four chains. Yet the chains still
disagreed. Under the fallback, child 184 took only 5 to 12 different first
dates per chain. Within-chain correlation of the scale and exponent
ranged from −0.76 to 0.71.

In the greenhouse, 314 dates were unknown after entry. The pilot left
66.00%, 0.08% and zero untouched for one date, a batch of 18 and a
shuffled pass. The pass changed 127,038 dates in 160,768 attempts.
The production fallback gave only about 32 attempts per date per chain
after warmup. Plant 320 visited 21 to 27 first dates per chain. The
correlation between the scale and exponent ranged from 0.57 to 0.87.
These two parameters can compensate for each other. The improvement
over the earlier run cannot be attributed to a different date kernel
because both analyses used the same single-date update.

A useful next experiment would allocate the same elapsed time to repeated
batches and single dates, with identical dispersed starts. Track dates and
rates together, count effective draws per second and report every seed.
The fixed-rate experiment isolates coverage only. A pass takes much more
work per sweep. The current evidence cannot settle whether jointly moving
dates and rates would resolve the dependence.

#### How much work these checks used

Each hosted Linux runner had four virtual cores. Julia 1.13.5 used one
Julia thread and one BLAS thread. The documentation environment included
DataFrames 1.8.3, Distributions 0.25.137, PhyloModels 0.4.1 and PhyloTrees
0.12.1. The job logs contain the full environment. Times include first
use and the comparisons within each lesson. Compilation is part of elapsed
time. Allocation sums temporary storage over the whole run. Fit size
measures the primary fit in memory after sampling. GB and MB use powers
of 1,000.

| Lesson | Processor | Pilot seconds | Total seconds | Compilation seconds | Allocated GB | Fit MB |
|---|---|---:|---:|---:|---:|---:|
| SIS | EPYC 7763 | 29.64 | 57.68 | 56.63 | 8.02 | 21.73 |
| Reporting | Xeon 8573C | 25.58 and 12.28 | 131.45 | 69.92 | 100.56 | 82.34 |
| Attribution | EPYC 7763 | 16.80 and 13.88 | 69.21 | 68.14 | 8.41 | 27.79 |
| SIR | EPYC 9V45 | 30.70 | 54.99 | 52.62 | 9.93 | 33.62 |
| Specimens | Xeon 6975P-C | 28.07 for MCMC | 63.64 | 59.15 | 16.57 | 26.87 |
| Hagelloch | EPYC 9V45 | 147.48 | 226.39 | 29.55 | 182.96 | 1,347.31 |
| Greenhouse | EPYC 7763 | 133.00 | 570.67 | 52.38 | 36.28 | 856.03 |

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
