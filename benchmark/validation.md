# Four-chain validation

These experiments check inference on known targets and on a simulated SIR
outbreak with uncertain source order. A [separate three-person check](compact_sources.md)
compares conventional and TN fits, then adds sequence evidence to test
the joint, split and slice-based PhyloILM updates.

Run the scripts from the repository root. They write diagnostic CSVs
and PNGs to the requested directories. They do not save chains.
Use `PATHOGEN_PILOT=true` for shorter runs to check compilation,
timing and memory.

```sh
julia --project=docs -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GKSwstype=100
julia --project=docs benchmark/validation.jl /tmp/pathogen-history
julia --project=docs benchmark/recurrent_sources.jl /tmp/pathogen-episodes
julia --project=docs benchmark/sir_validation.jl /tmp/pathogen-sir
```

The SIS and two-date experiments used revision
`41ef7dc96f4444a73f80ff99382c5946d0c10173`. The SIR comparison used
`c7e0a6416d0865fab3d3b6044282e2e634a0618b`. Both used Julia 1.13.5,
Pathogen 0.6.0 and MCMCDiagnosticTools 0.3.20. Each Julia process was
pinned to one logical CPU on an Intel Xeon Gold 5118. Timings describe
this shared Linux machine. Use the exact targets and uncertainty estimates
for a numerical comparison on another machine.

The repeat runs used
`d11bcd897bb5902b0bce3a38b02bb3320697337c` in the same Julia environment.
All full-length estimates and diagnostics agreed to within relative
tolerance 10⁻¹⁰ or absolute tolerance 10⁻¹². This comparison excludes
timings, throughput and prefixes selected by elapsed time. The 12
[original likelihood](likelihood.jl) scores matched the merged base at
printed precision. The [history benchmark](history.md) reproduced the
scores and retained storage figures for all 60 configurations.

The [diagnostic code](diagnostics.jl) uses every production draw for
rank-normalized split R̂, bulk and tail effective sample sizes (ESS) and
the Monte Carlo standard error (MCSE) of the mean. ESS/s means bulk ESS
per production second across all four chains. A dash in a tail column
means that a tail indicator was constant, as often happens for binary
variables or a point mass at the end of follow-up. Its ESS is undefined.
These MCSEs describe finite-simulation error, separate from uncertainty in
a person's history.

## One test and hidden SIS histories

The [fixed-window script](validation.jl) starts four independent streams
from seed 81926. The starting histories have 0, 1, 2 and 3 jumps. Each
chain runs 1,000 warmup and 20,000 production sweeps, giving 80,000
retained draws per scenario. A separate dry run compiles the sampler
first. The full script took 78.8 s including startup, checks,
diagnostics and plotting. The times below separate chain setup, warmup and
production in seconds. The dry run includes compilation of newly encountered
types and 20 sweeps. Setup includes any reference calculation.

| Scenario | Dry run | Setup | Warmup | Production |
| --- | ---: | ---: | ---: | ---: |
| Negative test | 1.747 | 0.00029 | 0.007 | 0.112 |
| Ignorable missed visit | 0.512 | 0.00040 | 0.132 | 0.103 |
| Interacting people | 1.164 | 0.00061 | 0.019 | 0.454 |
| Lower sensitivity | 0.001 | 0.00041 | 0.019 | 0.461 |
| Uncertain risk and sensitivity | 1.945 | 0.00392 | 0.022 | 0.497 |
| Two unordered dates, conventional | 0.841 | 0.00027 | 0.003 | 0.063 |
| Two unordered dates, TN | 1.126 | 0.00025 | 0.007 | 0.123 |

For a susceptible person with acquisition and recovery rates 0.5 over
`T = log(4)`, the chance of no acquisition is 1/2. Infectiousness at
*T* has probability 3/8. With sensitivity 0.8 and specificity 0.9, a
negative test has probability `0.2 × 3/8 + 0.9 × 5/8 = 51/80`.
The chance of being infectious given a negative is 2/17. The chance of
never having acquired infection is 12/17, leaving 5/17 for any acquisition
and 3/17 for a past acquisition followed by recovery. Under ignorable
missingness, a missed visit leaves both prior probabilities unchanged.
[Deterministic identities](../test/history_observations.jl) run in the
test suite independently of the sampling check.

| Scenario and quantity | Reference | Estimate | MCSE | R̂ | Bulk ESS | Tail ESS | ESS/s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Negative, acquired | 0.29412 | 0.29279 | 0.00215 | 1.00004 | 44,688 | — | 397,609 |
| Negative, infectious | 0.11765 | 0.11545 | 0.00150 | 1.00003 | 45,269 | — | 402,785 |
| Missed, acquired | 0.50000 | 0.49696 | 0.00176 | 0.99997 | 80,959 | — | 789,413 |
| Missed, infectious | 0.37500 | 0.37133 | 0.00170 | 0.99998 | 81,134 | — | 791,116 |
| Interacting, acquired | 0.52307 | 0.52448 | 0.00336 | 1.00015 | 22,107 | — | 48,738 |
| Interacting, infectious | 0.27960 | 0.28246 | 0.00286 | 1.00025 | 24,816 | — | 54,709 |
| Interacting, jumps | 0.86550 | 0.86829 | 0.00701 | 1.00022 | 20,433 | 22,107 | 45,047 |
| Interacting, first time capped at T | 1.04397 | 1.04115 | 0.00270 | 1.00027 | 21,431 | — | 47,248 |
| Lower sensitivity, acquired | 0.64939 | 0.64997 | 0.00247 | 1.00002 | 37,417 | — | 81,137 |
| Lower sensitivity, infectious | 0.44915 | 0.45221 | 0.00263 | 1.00009 | 35,949 | — | 77,953 |
| Uncertain, external rate | 0.43926 | 0.43792 | 0.00188 | 1.00011 | 29,467 | 31,276 | 59,324 |
| Uncertain, sensitivity | 0.79252 | 0.79294 | 0.00060 | 1.00003 | 43,151 | 37,824 | 86,873 |

For the uncertain model the priors are `Gamma(2, 0.25)` on the acquisition
rate and `Beta(8, 2)` on sensitivity. The four initial rates range from
0.06 to 1.7 and sensitivities from 0.4 to 0.98. Beta moments and numerical
integration over the rate give the references. Doubling the integration
grid from 30,000 to 60,000 intervals on [0, 15] changed all estimates by
less than 1e-10. Each chain uses an independent prior proposal followed
by a likelihood correction.

### Interaction, dates and conditional attribution

The [SIS visit example](../examples/SIS%20Simulation%20and%20Inference/sis_visits.jl) generates the interacting
data with `MersenneTwister(618)` on Julia 1.13.5. Random streams can
change across Julia versions. The validation fixes the observed values
and the known path, so a change of stream cannot change the target.
Both people start susceptible. Each faces external pressure 0.5 plus
1 when the other is infectious, with recovery rate 0.5. Person 2 acquired
infection at 0.6762752085397787 and did not recover during follow-up.
Person 1 tests negative at *T*/3, misses the visit at 2*T*/3 and tests
negative at *T*.
Person 2 tests negative at *T*/3 and positive at *T*.

An [independent matrix calculation](../test/interaction_oracle.jl)
distinguishes never infected, infectious and susceptible after recovery.
The known person's waiting time and acquisition rate both weight the
hidden person's trajectory. An augmented matrix exponential integrates
expected jump counts and time until first acquisition or the endpoint.
If person 1 first acquires after person 2, the conditional probability
of an internal parent is 2/3. Earlier first acquisitions can only be
external. This is an independent check on retrospective attribution.

| Test sensitivity | Conditional quantity given acquisition | Reference | Estimate | MCSE |
| ---: | --- | ---: | ---: | ---: |
| 0.8 | First acquisition time | 0.73183 | 0.72823 | 0.00238 |
| 0.8 | Person 2 was the first source | 0.37549 | 0.36908 | 0.00324 |
| 0.6 | First acquisition time | 0.70578 | 0.70527 | 0.00179 |
| 0.6 | Person 2 was the first source | 0.35431 | 0.35222 | 0.00220 |

The conditional mean is the ratio of the mean numerator to the
occurrence frequency. Its MCSE uses the centered numerator minus the
estimated mean times the occurrence indicator, divided by that frequency.
This retains the time grid and autocorrelation of draws with no episode.
The capped date in the main table assigns *T* to those draws solely for
a separate, always-defined diagnostic.

### Unordered acquisition dates

With C contributing rate 1 to each of A and B, the first of A and B
contributes 99 to the other. Each ordering has probability 1/2. The
[enumeration](../examples/Source%20Attribution/attribution.jl) gives mass 0.495 for each
direct edge and 0.005 for each ordering with C as both parents.
`ExchangePaths()` starts two chains in each order and preserves the two
given dates. The conventional estimate averages conditional probabilities,
while the joint estimate counts retained edges. For the source rows,
ESS/s includes extraction of those probabilities or links.

| Fit and quantity | Exact | Estimate | MCSE | R̂ | Bulk ESS | Tail ESS | ESS/s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Conventional, A first | 0.500 | 0.49957 | 0.00177 | 1.00001 | 79,679 | — | 1,257,955 |
| Conventional, B infected A | 0.495 | 0.49542 | 0.00175 | 1.00001 | 79,679 | — | 377,332 |
| TN, A first | 0.500 | 0.50341 | 0.00177 | 0.99999 | 79,644 | — | 647,687 |
| TN, B infected A | 0.495 | 0.49188 | 0.00177 | 1.00000 | 79,555 | — | 629,128 |

Visual checks of the four traces for all seven fixtures showed overlapping
block means, with occasional excursions in the interacting model. The
largest R̂ was 1.00027. All comparisons to a reference passed the
predefined six-MCSE tolerance. The small systems and short production
times make the throughput figures specific to these fixtures.

## Follow two links through a recurrent episode

The [recurrent-source script](recurrent_sources.jl) uses the interacting
example at sensitivity 0.8. Call the hidden person A and the known person
B. In this fixture, the exact probability that A infected B is 0.135538.
The probability of **A₁ → B₁ → A₂** is 0.008517. It includes draws with
no A episode or just one in the denominator. A later acquisition by A
does not invalidate the two specified links.

The [reference calculation](../test/interaction_oracle.jl) restricts the
pre-B paths to A's first infectious episode at B's acquisition and
multiplies by the conditional probability 2/3 that A was B's source.
After that instant A must recover, then acquire from B. An external
second acquisition competes at rate 0.5 and rules out the specified
links. The calculation tracks the two possible final states after a
successful return and applies the final negative-test likelihood.

Three workflows target these same quantities.

- **Retrospective** uses `WholePath()` in a conventional fit and computes
  source probabilities for each retained path.
- **Temporary** adds `WithSources(ShiftTime(0.25))` to each conventional
  sweep. It discards the temporary links before retaining the draw.
- **Retained** uses `WholePath()` followed by `ShiftTime(0.25)` in a TN
  fit. It checks whether both links are present in the same sampled network.

The first two estimates average the product of the two conditional
probabilities **within each draw**. The product is zero when either
required episode is absent. Multiplying two means across draws would
lose the dependence on timing and occurrence.

The run used seed 81926 and the four starts described above. Each chain
ran 1,000 warmup and 50,000 production sweeps. Times are seconds across
all four chains. Extraction includes all four requested summaries. Saved
fits occupied 60.5 MB, 60.5 MB and 83.3 MB, respectively.

| Workflow | Dry run | Setup | Warmup | Production | Extraction | Matched sweeps per chain |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Retrospective | 4.283 | 0.00074 | 0.027 | 1.335 | 0.498 | 50,000 |
| Temporary | 1.261 | 0.00087 | 0.050 | 2.668 | 0.665 | 27,495 |
| Retained | 1.585 | 0.00059 | 0.031 | 1.827 | 0.119 | 47,091 |

For comparable cost we take prefixes of each run using its measured
average time per sweep, including extraction, up to a common 1.833 s.

| Workflow | Quantity | Estimate | MCSE | R̂ | Bulk ESS | Tail ESS | ESS/s |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Retrospective | A acquired | 0.524095 | 0.002148 | 1.00001 | 54,036 | — | 29,481 |
| Retrospective | A infectious | 0.278915 | 0.001792 | 1.00002 | 62,596 | — | 34,152 |
| Retrospective | A infected B | 0.137163 | 0.001336 | 1.00009 | 40,697 | — | 22,204 |
| Retrospective | A₁ → B₁ → A₂ | 0.009018 | 0.000277 | 1.00006 | 51,194 | 51,194 | 27,931 |
| Temporary | A acquired | 0.527205 | 0.002867 | 1.00011 | 30,324 | — | 16,544 |
| Temporary | A infectious | 0.281988 | 0.002443 | 1.00013 | 33,928 | — | 18,511 |
| Temporary | A infected B | 0.139074 | 0.001651 | 1.00007 | 26,903 | — | 14,678 |
| Temporary | A₁ → B₁ → A₂ | 0.008337 | 0.000341 | 1.00010 | 31,200 | 31,200 | 17,022 |
| Retained | A acquired | 0.523932 | 0.002194 | 1.00011 | 51,823 | — | 28,274 |
| Retained | A infectious | 0.279082 | 0.001838 | 1.00004 | 59,547 | — | 32,489 |
| Retained | A infected B | 0.138567 | 0.001380 | 1.00009 | 62,669 | — | 34,192 |
| Retained | A₁ → B₁ → A₂ | 0.008876 | 0.000305 | 1.00002 | 94,480 | 94,480 | 51,548 |

The traces of block means overlap across chains. For the rare two-link
event some blocks have no occurrences and others show short spikes.
All three matched estimates for the two-link event are within two MCSEs
of the reference. The largest difference across all 12 matched estimates
is 2.19 MCSEs. For the rare event, both the 5th and 95th percentiles
are zero. The corresponding indicators coincide and have the same ESS.
For the other three outcomes, the upper indicator is constant and tail
ESS is undefined. These measurements compare complete
workflows with different moves and estimators on a small example.

## SIR infection order on the notebook data

The [SIR comparison](sir_validation.jl) reuses the
notebook's 100-person simulation with seed 11235, the same two delay
distributions with forcing and the same five-day bounds. The first
initialization stream continues the data-generating stream. The other
three use seeds 11236–11238. Each uses 5,000 attempts. The two samplers
start with identical copies of the four chains and RNGs. The initial
differences in infection times for cases 22 and 83 range from −0.5812
to 2.5579. Both use `SIRTimeGibbs(link_rate=1.0)`. One also attempts
100 parent–child reversals per sweep. Each adapts for 2,000 sweeps.
The script checks the frozen covariances and replays stored draws at
intervals of 100 sweeps.

Compilation and a short dry run took 6.23 s, then shared initialization
took 7.89 s. The linked-only run used 16.72 s for warmup and 73.77 s for
9,000 production sweeps per chain. With reversals, warmup took 17.80 s
and 8,000 production sweeps took 71.78 s. Retained fits occupied 191.1 MB
and 174.7 MB respectively. The following comparison uses a common
production budget of about 72 seconds, retaining the first 8,757 and
8,000 sweeps per chain according to the measured mean cost per sweep.

| Quantity | Moves | Mean | MCSE | R̂ | Bulk ESS | Tail ESS | ESS/s |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Outside hazard | Linked | 0.0001609 | 0.0000033 | 1.0051 | 1,567 | 1,805 | 21.8 |
| Outside hazard | With reversals | 0.0001592 | 0.0000033 | 1.0017 | 1,593 | 1,639 | 22.2 |
| Distance exponent | Linked | 3.8008 | 0.00309 | 1.0041 | 1,737 | 3,004 | 24.2 |
| Distance exponent | With reversals | 3.8047 | 0.00287 | 1.0022 | 1,993 | 2,830 | 27.8 |
| Removal coefficient | Linked | 0.09873 | 0.00023 | 1.0019 | 2,212 | 3,099 | 30.8 |
| Removal coefficient | With reversals | 0.09882 | 0.00024 | 1.0034 | 2,106 | 2,670 | 29.3 |
| Mean infection time | Linked | 19.9200 | 0.00264 | 1.0012 | 3,997 | 10,022 | 55.7 |
| Mean infection time | With reversals | 19.9261 | 0.00244 | 1.0006 | 4,519 | 10,254 | 63.0 |
| Time of 22 | Linked | 6.1827 | 0.06430 | 1.0406 | 113 | 1,222 | 1.58 |
| Time of 22 | With reversals | 6.1127 | 0.00664 | 1.0001 | 12,254 | 18,667 | 170.7 |
| Time of 22 minus 83 | Linked | 0.16954 | 0.07229 | 1.1234 | 37 | 185 | 0.51 |
| Time of 22 minus 83 | With reversals | 0.11086 | 0.00387 | 1.0004 | 14,495 | 26,643 | 201.9 |
| 22 first | Linked | 0.33251 | 0.09693 | 1.2109 | 24 | — | 0.33 |
| 22 first | With reversals | 0.40934 | 0.00454 | 1.0006 | 11,721 | — | 163.3 |
| 22 infected 83 | Linked | 0.32874 | 0.09653 | 1.2101 | 24 | — | 0.33 |
| 22 infected 83 | With reversals | 0.40644 | 0.00450 | 1.0006 | 11,898 | — | 165.8 |
| 83 infected 22 | Linked | 0.65816 | 0.09696 | 1.2062 | 24 | — | 0.33 |
| 83 infected 22 | With reversals | 0.58425 | 0.00452 | 1.0006 | 11,872 | — | 165.4 |

**The linked-only case order and source estimates mix poorly.** The
traces stay in one order for thousands of sweeps while the mean date
looks stable. The four estimates of the probability that 22 came first
are 0.418, 0.148, 0.115 and 0.648. These discrepancies make the pooled
estimates and their reported MCSEs unreliable. With reversals the order
traces repeatedly cross and the four estimates are 0.405, 0.415, 0.401
and 0.417. Across the full runs, three of 99 individual dates had
R̂ above 1.01 with linked shifts alone, with maximum 1.0408. None did
with reversals, with maximum 1.0029.

The risk parameters show much smaller changes in effective sample rate.
This comparison concerns a particular data set and bounded SIR target.
It gives no ranking for other data, recurrent graphs or genetic likelihoods.

## Comparing Julia versions

For a portable input check, run [the SIS input script](portable_inputs.jl)
once in each Julia environment. Give the second run the first directory
as a reference. From the repository root with the examples environment
instantiated, run the following to check both modes locally.

```sh
inputs=$(mktemp -d)
julia --project=docs benchmark/portable_inputs.jl "$inputs/first"
julia --project=docs benchmark/portable_inputs.jl "$inputs/next" "$inputs/first"
```

For Julia before 1.13, use an environment with this checkout and
StableRNGs.jl available on the load path. The recorded comparison
used StableRNGs 1.1.0. It simulates two people with the SIS
rates and visit schedule above, with seeds 618 through 681. A separate
stream with seed increased by 10,000 draws the episode links. Simulation
and observation share the data stream. A change to a sampling algorithm
can still change the generated observations.

The `inputs.tsv` file records the visits (`+`, `-` and `.` for positive,
negative and missed), number of jumps and log scores. In `jumps.tsv`,
`parent` and `parent_id` identify the source person and episode. Both are
zero for external pressure and −1 for a recovery. The script compares
discrete fields exactly and uses absolute and relative tolerances of
10⁻¹² for times and scores. Its 100-sweep example checks the interface.
It makes no comparison of sampled parameter values or fitted paths.

Julia 1.1.1, 1.10.14, 1.13.5 and 1.15.0-DEV.1293 gave identical results
for all 64 simulations, including 15 empty paths, 117 jumps, 24 internal
links, 86 positive tests, 170 negative tests and 64 missed visits. The
posterior tables above use a separate set of fixed observations. Switching from `MersenneTwister(618)` to `StableRNG(618)`
changes the final result for person 1 from negative to positive on Julia
1.13.5. Keep those data fixed when comparing fitted estimates.

## Matching benchmark revisions

The recorded runs preceded upstream PR #61, which added a compatibility
entry for Statistics and sorted the root project file. The review branch
starts at the new upstream tip. The table gives the corresponding commit
on that branch for each measurement. In every pair, the only file that
differs is `Project.toml`. The recorded revision identifies what ran.

| Measurement | Recorded revision | Revision on the review branch |
| --- | --- | --- |
| Original likelihood baseline | `b61b50b` | `f795a89` |
| Reference before rate specialization | `05e3778` | `a839af5` |
| History replay and storage | `857062d` | `3be85a9` |
| SIR dates, order and sources | `c7e0a64` | `8cf8aa3` |
| SIS, recurrent links and two dates | `41ef7dc` | `0e7a9c4` |
| One-pass integrals and repeat runs | `d11bcd8` | `3b6d63a` |

The full suites and benchmarks were checked again after the metadata
change. On Julia 1.13.5, all 12 `benchmark/likelihood.jl` scores at
200, 400 and 800 people matched the updated base `f795a89` at printed
precision. At 800 people, warmed workspace replay without caching took
4.768 ms on the base and 4.859 ms at `908616a`. With caching, times were
5.434 and 5.799 ms, respectively. These are the minimum of five repeats.
They do not establish a general speedup or slowdown.

The history measurements at `908616a` reproduced all 60 scores and
storage figures. With 400 people, 400 jumps and eight potential sources,
the full, sparse, factorized and total-only replays took 51.672, 14.902,
4.220 and 3.013 ms, respectively. Direct totals used 16,208 bytes of
workspace. A distance matrix retained 1,280,048 bytes.
