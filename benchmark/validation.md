# Four-chain validation

These experiments check inference on known targets and on a simulated SIR
outbreak with uncertain source order. Run the scripts from the repository
root. They write diagnostic CSVs and PNGs to the requested directories.
They do not save chains. Use `PATHOGEN_PILOT=true` for shorter runs to
check compilation, timing and memory.

```sh
julia --project=examples -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GKSwstype=100
julia --project=examples benchmark/validation.jl /tmp/pathogen-history
julia --project=examples benchmark/sir_validation.jl /tmp/pathogen-sir
```

The runs here used source `b58e4e4dd4cb772143b6621b8a2a3c43dfd2e7eb`,
Julia 1.13.5, Pathogen 0.6.0 and MCMCDiagnosticTools 0.3.20. Each Julia
process was pinned to one logical CPU on an Intel Xeon Gold 5118. Timings
describe this shared Linux machine. Use the exact targets and uncertainty
estimates for a numerical comparison on another machine.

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
first. The full script took 78.3 s including startup, checks,
diagnostics and plotting. The times below separate chain setup, warmup and
production in seconds. The dry run includes compilation of newly encountered
types and 20 sweeps. Setup includes any reference calculation.

| Scenario | Dry run | Setup | Warmup | Production |
| --- | ---: | ---: | ---: | ---: |
| Negative test | 1.481 | 0.00035 | 0.007 | 0.110 |
| Ignorable missed visit | 0.445 | 0.00047 | 0.142 | 0.111 |
| Interacting people | 1.060 | 0.00050 | 0.018 | 0.459 |
| Lower sensitivity | 0.001 | 0.00036 | 0.019 | 0.444 |
| Uncertain risk and sensitivity | 1.811 | 0.00444 | 0.026 | 0.500 |
| Two unordered dates, conventional | 0.737 | 0.00024 | 0.003 | 0.065 |
| Two unordered dates, TN | 1.084 | 0.00033 | 0.010 | 0.282 |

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
| Negative, acquired | 0.29412 | 0.29279 | 0.00215 | 1.00004 | 44,688 | — | 405,878 |
| Negative, infectious | 0.11765 | 0.11545 | 0.00150 | 1.00003 | 45,269 | — | 411,162 |
| Missed, acquired | 0.50000 | 0.49696 | 0.00176 | 0.99997 | 80,959 | — | 728,943 |
| Missed, infectious | 0.37500 | 0.37133 | 0.00170 | 0.99998 | 81,134 | — | 730,515 |
| Interacting, acquired | 0.52307 | 0.52448 | 0.00336 | 1.00015 | 22,107 | — | 48,202 |
| Interacting, infectious | 0.27960 | 0.28246 | 0.00286 | 1.00025 | 24,816 | — | 54,108 |
| Interacting, jumps | 0.86550 | 0.86829 | 0.00701 | 1.00022 | 20,433 | 22,107 | 44,552 |
| Interacting, first time capped at T | 1.04397 | 1.04115 | 0.00270 | 1.00027 | 21,431 | — | 46,728 |
| Lower sensitivity, acquired | 0.64939 | 0.64998 | 0.00247 | 1.00002 | 37,417 | — | 84,293 |
| Lower sensitivity, infectious | 0.44915 | 0.45221 | 0.00263 | 1.00009 | 35,949 | — | 80,985 |
| Uncertain, external rate | 0.43926 | 0.43792 | 0.00188 | 1.00011 | 29,467 | 31,276 | 58,936 |
| Uncertain, sensitivity | 0.79252 | 0.79294 | 0.00060 | 1.00003 | 43,151 | 37,824 | 86,304 |

For the uncertain model the priors are `Gamma(2, 0.25)` on the acquisition
rate and `Beta(8, 2)` on sensitivity. The four initial rates range from
0.06 to 1.7 and sensitivities from 0.4 to 0.98. Beta moments and numerical
integration over the rate give the references. Doubling the integration
grid from 30,000 to 60,000 intervals on [0, 15] changed all estimates by
less than 1e-10. Each chain uses an independent prior proposal followed
by a likelihood correction.

### Interaction, dates and conditional attribution

The [SIS visit example](../examples/sis_visits.jl) generates the interacting
data with seed 618. The validation fixes the realized values so changing
a simulator's random stream cannot change the target. Both people start
susceptible. Each faces external pressure 0.5 plus 1 when the other is
infectious, with recovery rate 0.5. Person 2 acquired infection at
0.6762752085397787 and did not recover during follow-up. Person 1 tests
negative at *T*/3, misses the visit at 2*T*/3 and tests negative at *T*.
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
[enumeration](../examples/attribution.jl) gives mass 0.495 for each
direct edge and 0.005 for each ordering with C as both parents.
`ExchangePaths()` starts two chains in each order and preserves the two
given dates. The conventional estimate averages conditional probabilities,
while the joint estimate counts retained edges. For the source rows,
ESS/s includes extraction of those probabilities or links.

| Fit and quantity | Exact | Estimate | MCSE | R̂ | Bulk ESS | Tail ESS | ESS/s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Conventional, A first | 0.500 | 0.49958 | 0.00177 | 1.00001 | 79,679 | — | 1,226,891 |
| Conventional, B infected A | 0.495 | 0.49542 | 0.00175 | 1.00001 | 79,679 | — | 339,508 |
| TN, A first | 0.500 | 0.50341 | 0.00177 | 0.99999 | 79,644 | — | 282,460 |
| TN, B infected A | 0.495 | 0.49183 | 0.00177 | 0.99999 | 79,414 | — | 278,198 |

Visual checks of the four traces for all seven fixtures showed overlapping
block means, with occasional excursions in the interacting model. The
largest R̂ was 1.00027. All comparisons to a reference passed the
predefined six-MCSE tolerance. The small systems and short production
times make the throughput figures specific to these fixtures.

## SIR infection order on the notebook data

The [SIR comparison](sir_validation.jl) uses the merged package, the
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

Compilation and a short dry run took 5.83 s, then shared initialization
took 7.77 s. The linked-only run used 16.29 s for warmup and 73.04 s for
9,000 production sweeps per chain. With reversals, warmup took 17.68 s
and 8,000 production sweeps took 71.97 s. Retained fits occupied 191.1 MB
and 174.7 MB respectively. The following comparison uses a common
production budget of about 72 seconds, retaining the first 8,868 and
8,000 sweeps per chain according to the measured mean cost per sweep.

| Quantity | Moves | Mean | MCSE | R̂ | Bulk ESS | Tail ESS | ESS/s |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Outside hazard | Linked | 0.0001605 | 0.0000033 | 1.0050 | 1,579 | 1,839 | 21.9 |
| Outside hazard | With reversals | 0.0001592 | 0.0000033 | 1.0017 | 1,593 | 1,639 | 22.1 |
| Distance exponent | Linked | 3.8001 | 0.00309 | 1.0036 | 1,741 | 2,822 | 24.2 |
| Distance exponent | With reversals | 3.8047 | 0.00287 | 1.0022 | 1,993 | 2,830 | 27.7 |
| Removal coefficient | Linked | 0.09871 | 0.00023 | 1.0018 | 2,246 | 3,126 | 31.2 |
| Removal coefficient | With reversals | 0.09882 | 0.00024 | 1.0034 | 2,106 | 2,670 | 29.3 |
| Mean infection time | Linked | 19.9203 | 0.00262 | 1.0013 | 4,053 | 10,095 | 56.3 |
| Mean infection time | With reversals | 19.9261 | 0.00244 | 1.0006 | 4,519 | 10,254 | 62.8 |
| Time of 22 | Linked | 6.1809 | 0.06354 | 1.0402 | 115 | 1,257 | 1.60 |
| Time of 22 | With reversals | 6.1127 | 0.00664 | 1.0001 | 12,254 | 18,667 | 170.3 |
| Time of 22 minus 83 | Linked | 0.16774 | 0.07208 | 1.1233 | 37 | 191 | 0.51 |
| Time of 22 minus 83 | With reversals | 0.11086 | 0.00387 | 1.0004 | 14,495 | 26,643 | 201.4 |
| 22 first | Linked | 0.33460 | 0.09673 | 1.2108 | 24 | — | 0.33 |
| 22 first | With reversals | 0.40934 | 0.00454 | 1.0006 | 11,721 | — | 162.9 |
| 22 infected 83 | Linked | 0.33085 | 0.09633 | 1.2099 | 24 | — | 0.33 |
| 22 infected 83 | With reversals | 0.40644 | 0.00450 | 1.0006 | 11,898 | — | 165.3 |
| 83 infected 22 | Linked | 0.65612 | 0.09672 | 1.2059 | 24 | — | 0.34 |
| 83 infected 22 | With reversals | 0.58425 | 0.00452 | 1.0006 | 11,872 | — | 165.0 |

**The linked-only case order and source estimates mix poorly.** The
traces stay in one order for thousands of sweeps while the mean date
looks stable. The four estimates of the probability that 22 came first
are 0.413, 0.147, 0.126 and 0.653. These discrepancies make the pooled
estimates and their reported MCSEs unreliable. With reversals the order
traces repeatedly cross and the four estimates are 0.405, 0.415, 0.401
and 0.417. Across the full runs, three of 99 individual dates had
R̂ above 1.01 with linked shifts alone, with maximum 1.0408. None did
with reversals, with maximum 1.0029.

The risk parameters show much smaller changes in effective sample rate.
This comparison concerns a particular data set and bounded SIR target.
It gives no ranking for other data, recurrent graphs or genetic likelihoods.
