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

The four-chain example used Julia 1.10.14, a static recommendation,
MersenneTwister seed 53, 250 warmup sweeps and 10,000 production sweeps
per chain. The two conditional source estimates had about 4,083 and
6,163 effective draws. These are computational checks of a specified
model. They do not validate the assumptions for a field investigation.

Run `julia --project benchmark/v06/recovery.jl` for the independent-seed
check. The script sets a five-standard-error limit and checks effective
sample size and chain agreement. [The measurement protocol](README.md)
covers first use, timing, allocation, history size, pilot costs and
precision. The ordinary tests do not depend on hardware speed.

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
| Seven notebooks | Replace each in place. SIS uses the two-person example. Progression covers ascertainment. Attribution compares two orders. SIR uses a slice update. Phylogenetics uses weighted sequence evidence. Hagelloch and the greenhouse use explicit case bounds with the original data. |
| 30 interactive lessons | Retain all. Test every section of the single-file atlas with networking disabled. |
| 60 compatible planner choices and four incompatible choices | Retain all. The four total-rate studies cannot identify an individual source. `Plans.choices()` tests the refusal before building the 60 supported entries. |
| 14 move illustrations | Retain all. Simulate each selected change from a common history, then recompute its score. A deliberately impossible link illustrates rejection. Chosen examples cannot measure acceptance frequency. |
| Stored output, plot-specific helper scripts and old chain files | Retire. Recompute results from records and the applicable project environment. |
