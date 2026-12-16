# Do independent chains agree about the history?

In the simulated TN-ILM, moving strongly linked infections together made
the largest difference to the estimated mean infection date. It also
improved relative dates. The identity of an infector could still depend
strongly on the chain. Inspect **both dates and sources** before reporting
a transmission pathway.

## What to try

* **Simulated SIR TN-ILM.** Start with
  `SIRTimeGibbs(link_rate=1.0, reversals=100)` and the ordinary
  Metropolis risk block. Look at the [longer comparison](#fifty-thousand-sweeps-from-early-and-late-starts)
  and check the [assumptions](sir_times.md) first. The link threshold
  has units of inverse time and the number of reversal attempts was chosen
  for this population. For precision on the mean date, also try 0.1 in
  this model's units. Keep checking individual orders and sources even
  when every date moves.
* **Other disease progressions and user risk functions.** Keep the general
  batched proposal. Test smaller batches and the event scale separately.
  Use a finite adaptation period, inspect risk scales and measure the cost
  of a complete fit. Compare [risk updates](#risk-updates) on a fixed
  history before paying for a more expensive block at every sweep.
* **[PhyloILM](#phyloilm).** Check infection movement separately from
  removal movement. Try split parameter proposals, then check the same
  dates and sources under more than one history update. The original
  simulated observations exclude some cases. A sampler restricted to
  the observed cases cannot recover their missing paths.

The [example](../../examples/sampler_swaps.jl) changes one continuous
update at a time. [Run instructions](README.md) cover both models,
the four-chain comparisons and custom scalar diagnostics. The results
below are specific to these datasets. The scalar `iterate!` interface
keeps its general batched time update.

## TN-ILM event moves

Four chains ran for 10,000 sweeps each, with 5,000 attempts per
initialization. Each row below uses all 8,000 production sweeps per chain.
The estimates concern the within-draw mean of 99 finite infection dates.
The last column counts individual dates above 1.01, a descriptive check.

| Update | Production s | R-hat | Bulk ESS | Tail ESS | MCSE | Bulk/s | Dates above 1.01 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Five batches | 72.43 | 1.2025 | 15 | 37 | 0.0356 | 0.21 | 99 |
| Twenty batches | 169.39 | 1.147 | 21 | 93 | 0.0347 | 0.12 | 66 |
| Single-date Gibbs | 53.46 | 1.075 | 41 | 243 | 0.0274 | 0.77 | 28 |
| Gibbs plus linked groups | 59.44 | 1.001 | 3,696 | 9,138 | 0.00274 | 62.18 | 3 |
| Also shift all dates | 60.90 | 1.003 | 3,533 | 9,598 | 0.00279 | 58.01 | 3 |

At the common **74.69 s fit budget**, the five-batch, single-date and
linked variants retained 5,300, 8,000 and 6,900 draws per chain. Their
R-hats were 1.252, 1.075 and 1.0015 with bulk ESS of 12, 41 and 3,181.
ESS and MCSE are unreliable when the chains disagree. Dividing two
estimated ESS rates in this setting would exaggerate the evidence.

For individual 50, R-hat went from 2.397 to 1.001 with linked moves.
For the gap between the early and middle cases, it went from 1.289 to
1.0004. Every finite timestamp moved under both single-date and linked
Gibbs. The worst individual R-hat was 2.980 under the first and 1.038
under the second. Counting moved dates alone missed this difference.

In the earlier paired batch experiment at `bf339b4`, reducing the
five-batch σ from 1 to 0.25 increased the fraction of changed timestamps
from 1.59% to 12.13%. Mean-date R-hat went from 1.2025 to 1.598.
At twenty batches, conditioning on parents, marginalizing them and
conditioning with an extra common shift gave R-hats of 1.147, 1.332
and 1.074 in 170.46, 130.50 and 171.45 production seconds. None gave
adequate precision. The linked sampler in the main experiment needed
56,645 epidemic replays, compared with 687,859 for twenty batches.
It computes the time conditionals directly and refreshes the epidemic
score once after the date updates.

The link threshold is in the example's rate units. Lowering it from 1 to
0.1 gave 105.7 mean-date bulk ESS/s and raising it to 10 gave 9.2 in a
separate comparison. Both still left large source differences (maximum
distances 0.628 and 0.704). The following reversal comparison uses 1
throughout to isolate the additional move.

Adding a common offset to linked moves gave a mean of 19.9315 compared
with 19.9195 for linked moves alone. The difference was about three times
the root sum of squared MCSEs, a rough scale given the paired streams.
The worst individual R-hat rose to 1.091. The largest pairwise total
variation distance between chains' source distributions rose from 0.598
to 0.932. The common offset remains optional.

### A pair that changed the conclusion

The per-person scan singled out 22 and 83. With five batches each chain
held **one order throughout production**. Some chains held opposite
orders. The linked sampler alone gave an R-hat of 1.222
for the indicator that 22 was infected first. The chains estimated its
probability between 0.066 and 0.615.

A separate comparison added a marginal date exchange followed by a full
network redraw. For threshold 1 and the same ordinary starts, R-hat for
that order indicator was 1.019 and estimated bulk ESS was 529 in 69.23 s.
The linked control gave 14 in 61.10 s. With earlier and later starts
(initial mean dates 17.74–21.27), the indicator's R-hat went from 1.252
to 1.016. Mean-date R-hats alone were 2.446 for five batches and close
to 1.001 for both linked variants. The exchange still left two dates above
1.01 in the wider-start experiment. The choice of pair was exploratory.

For recipients 22 and 83, the largest pairwise difference between chains'
source distributions fell from 0.579 and 0.598 to 0.169 and 0.213 with the
exchange. With wider starts the distances fell from 0.586 and 0.662 to
0.305 and 0.316. The largest remaining distance was 0.439 for recipient 59.
These total variation distances equal half the sum of absolute differences
in parent frequencies, including outside introductions. Finite chains
can differ even if they sample the same distribution.

### Reversing transmissions

In a third comparison (`adf8c83`), the linked control exactly reproduced
the earlier scalar series for all four seeds. Jointly reversing a parent
and child at their two dates had a much larger effect on the disputed
pair than a marginal date exchange. Each reversal attempt draws from all
acquired cases. This keeps the reverse selection probability equal, even
when many choices fall outside the support.

| Update | Production s | R-hat for 22 before 83 | Order bulk ESS | Worst date R-hat | Largest source distance |
| --- | ---: | ---: | ---: | ---: | ---: |
| Linked | 62.09 | 1.222 | 14 | 1.038 | 0.598 |
| Plus one marginal exchange at 0.1 | 70.05 | 1.014 | 289 | 1.009 | 0.252 |
| Plus 100 joint reversals | 65.01 | 1.0006 | 11,721 | 1.003 | 0.077 |
| Both additions | 73.81 | 1.0001 | 10,175 | 1.002 | 0.068 |

With reversals alone the four chains put the probability of 22 before
83 between 0.401 and 0.417. The pooled estimate was 0.409 (MCSE 0.0045).
For all 99 acquired cases the median infection-date bulk ESS per second
rose from 86.9 to 124.6. Of 382 screened source indicators in the linked
control, 31 had R-hat above 1.01. With reversals, none of the 372
estimable indicators crossed it. One additional indicator stayed
constant. This exploratory screen includes any source whose frequency
reached 5% in one chain. It can miss infrequent alternatives.

The reversal run kept 561,270 of 3,200,000 attempted reversals in
production, including moves later undone in the same sweep. The count
of full epidemic replays was 56,624 versus 56,645 without reversals.
The local [acceptance ratio](sir_times.md) visits only the interval between
the two dates. A marginal exchange instead needs a fresh epidemic score.
All four mean-date R-hats were at most 1.002.

At the common 85.44 s fit budget the reversal fit retained 7,500 sweeps
per chain. The order indicator had R-hat 1.0007 and bulk ESS 10,918.
The 8,000-draw control still had R-hat 1.222 and bulk ESS 14. In the
separate event experiment, even the linked sampler's reassuring mean-date
R-hat of 1.0015 at 74.69 s coincided with R-hat 1.287 for that order.
The 85.44 s comparison also held across recipients. Reversals gave a
worst date R-hat of 1.002 and largest source distance of 0.081, compared
with 1.038 and 0.598 in the linked control.

### Graph uncertainty

In the linked run the largest weak cluster had a median size of 66 of
100 people, with empirical 2.5% and 97.5% quantiles 43 and 100. Its
R-hat was 1.003 and bulk ESS was 5,479. The maximum number of secondary
cases had median 4 (3–6), R-hat 1.0003 and bulk ESS 11,321. The estimated
probability of 61 → 98 was 0.911 (MCSE 0.0016). This stable-looking edge
was chosen before fitting. It gave little indication of the disagreement
about 22 and 83. Ties at the upper limit left tail ESS undefined for both
the cluster size and the selected edge. These summaries use the direct
[sparse graph algorithms](../graphs/README.md) on individual draws.

### Fifty thousand sweeps from early and late starts

To check the shorter experiments, we repeated the TN comparison with
50,000 initialization attempts and 50,000 sweeps per chain at `8449df4`.
Two initial histories were moved toward early feasible dates and two
toward late ones. The initial means ranged from 17.745 to 21.192.
The data and seed convention stayed the same. This checks longer runs
from different histories on one epidemic.

| Time update | Production s | Fit s | Mean date | R-hat | Bulk ESS | Tail ESS | MCSE | Bulk/s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Five batches | 364.29 | 529.22 | 19.8874 | 1.4333 | 8.4 | 55 | 0.06367 | 0.023 |
| Linked | 303.06 | 452.34 | 19.9220 | 1.0002 | 18,012 | 47,757 | 0.00124 | 59.44 |
| Linked and 100 reversals | 320.34 | 473.77 | 19.9241 | 1.0003 | 20,767 | 46,686 | 0.00115 | 64.83 |

All 40,000 post-warmup sweeps per chain contribute. With five batches
the distance exponent had R-hat 1.0056 and bulk ESS 1,882. Outside
introductions and largest cluster size had R-hats below 1.002. Yet the
mean duration and the gap between early and middle cases had R-hats
1.327 and 1.448. With linked groups and reversals both were below 1.001.
The estimated distance exponents for the two linked fits were 3.8033
and 3.8032, with MCSEs of 0.00139 and 0.00143.

At a **452.34 s fit cap**, the respective numbers of draws per chain were
31,500, 40,000 and 37,500. The mean infection date gave R-hats 1.536,
1.0002 and 1.0003 with bulk ESS 7, 18,012 and 19,337. The five-batch ESS
is too small to estimate a reliable speed ratio.

| All retained sweeps | Dates above 1.01 | Worst date R-hat | Median date bulk/s | Largest source distance |
| --- | ---: | ---: | ---: | ---: |
| Five batches | 95 | 3.434 | 0.21 | 0.9994 |
| Linked | 1 | 1.035 | 88.3 | 0.2491 |
| Linked and 100 reversals | 0 | 1.0004 | 122.4 | 0.0412 |

Person 82 had the worst date R-hat in the five-batch fit. Person 22 was
the only date above 1.01 in the linked fit. After adding reversals, all
99 centered dates, 91 finite removal dates and 90 finite durations were
below 1.001 as well. Of the source indicators with estimable R-hat,
239 of 433, 7 of 366 and 0 of 360 exceeded 1.01, respectively. One
additional source indicator stayed constant in the reversal fit. The
largest estimable source R-hat there was 1.0007. Finite-sample agreement
on these summaries cannot rule out other plausible histories that none
of the chains visited.

At the same 452.34 s fit cap, 93, 1 and 0 individual dates exceeded
1.01. The largest source distances were 0.9994, 0.2491 and 0.0447.
The worst date R-hat with reversals was 1.0007 at that budget.
For the order of 22 and 83, linked moves alone still gave R-hat 1.171
and estimated bulk ESS 18. Adding reversals gave R-hat 1.0000 and
bulk ESS 52,527. With all retained draws, the latter fit put probability
0.4085 (MCSE 0.0021) on 22 coming first and 0.4050 (0.0021) on 22
transmitting to 83. The corresponding chain means for the order ranged
from 0.4051 to 0.4112.

### How much linkage helps?

We held the 100 reversal attempts fixed and varied the rate threshold
for moving linked groups. This comparison at `8449df4` used the original
four 10,000-sweep starts. The rate-1 control reproduced all four scalar
exports from the earlier reversal comparison. The two ESS rates refer to
the within-draw mean infection date and the order indicator for 22 and 83.

| Link rate | Production s | Mean date bulk/s | Order bulk/s | Worst date R-hat | Largest source distance |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.1 | 66.65 | 108.1 | 168.3 | 1.0024 | 0.072 |
| 1 | 64.19 | 70.4 | 182.6 | 1.0029 | 0.077 |
| 10 | 58.46 | 11.0 | 161.3 | 1.0243 | 0.119 |

At an 80.79 s fit budget, rates 0.1, 1 and 10 gave mean-date bulk ESS
6,163, 4,075 and 644 in 6,700, 7,100 and 8,000 retained draws per chain.
Fifteen dates exceeded 1.01 at rate 10 and none at the other two rates.
The lower threshold is promising for date precision on this example.
The rate-1 configuration has the longer stress test and the highest
order ESS rate of the three in this comparison. We leave the rate and
number of reversals configurable.

## Risk updates

The four methods used the same specialized, parent-conditioned SIR
density, prior and natural-scale starts. For a fixed simulated history,
integration of full likelihood replays gave posterior means 0.000165624
for the outside rate, 3.82918 for the distance exponent and 0.102001 for
the removal coefficient. Across four 10,000-sweep chains, the raw Metropolis
estimate of the exponent was 3.8216 with MCSE 0.00208. That 3.6 MCSE
discrepancy warranted an independent repeat despite R-hat 1.0015.

The table gives **bulk ESS per production second**. The fixed column
holds the complete history and network constant. The other columns use
full sweeps with the same linked date update and full source redraw.

| Risk step | Fixed exponent | Joint exponent | Joint removal coefficient | Joint outside rate | Joint mean date | Joint s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ordinary Pathogen MH | — | 26.4 | 33.6 | 23.9 | 61.9 | 59.70 |
| Raw adaptive MH | 1,277 | 24.5 | 31.1 | 22.1 | 57.3 | 64.52 |
| Transformed adaptive MH | 1,019 | 28.4 | 34.6 | 34.2 | 59.8 | 65.95 |
| Random-order slice | 1,268 | 139.6 | 209.7 | 138.6 | 36.0 | 106.84 |
| Unit-metric NUTS | 1,896 | 152.7 | 247.1 | 32.4 | 38.3 | 100.53 |

The ordinary and specialized raw updates produced identical saved scalar
series. Building a specialized target and replaying accepted candidates
cost extra time. At the common 82.56 s total-fit cap, ordinary MH, slice
and NUTS yielded mean-date bulk ESS of 3,696, 1,728 and 2,115. The latter
two methods were useful for risk parameters but the epidemic history
remained a separate problem. Even with NUTS, the largest difference in
empirical source distributions across chains was 0.743 for recipient 22.
Across these five fits, estimated means ranged from 3.8007 to 3.8037 for
the exponent, 0.09860 to 0.09881 for removal and 19.9176 to 19.9232 for
the mean infection date. These aggregate checks miss the disputed pair.

The unit-metric NUTS fits had 31 fixed and 30 joint warmup divergences,
and zero production divergences. Joint production used 372,626 gradient
evaluations with mean tree depth 2.67, maximum 6 and final step sizes
0.100–0.105. In the linked control, within-chain correlations between the
removal coefficient and mean duration were −0.23 to −0.20. Mean duration
already had bulk ESS 5,227. We did not change duration coordinates.

### Independent repeat and diagonal NUTS

At `e323b9c` we kept the conditional data and four dispersed parameter
starts fixed, changed the streams to seeds 12235–12238, and ran 42,000
sweeps per chain. After 2,000 warmup sweeps, raw MH gave an exponent
mean of 3.82885 (MCSE 0.00108). All 15 means from the five methods
were within 1.6 estimated MCSEs of numerical integration. The 3.6 MCSE
difference in the shorter raw run did not recur.

| Fixed-history update | Seconds | Exponent R-hat | Bulk ESS | Tail ESS | MCSE | Exponent bulk/s | Outside rate bulk/s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Raw MH | 11.91 | 1.0002 | 11,671 | 14,969 | 0.001081 | 980 | 943 |
| Transformed MH | 14.93 | 1.0002 | 13,861 | 19,115 | 0.000985 | 929 | 974 |
| Slice | 122.43 | 1.0000 | 158,181 | 117,474 | 0.000292 | 1,292 | 1,057 |
| Unit NUTS | 89.46 | 1.0000 | 174,435 | 127,799 | 0.000277 | 1,950 | 315 |
| Diagonal NUTS | 56.30 | 1.0000 | 135,410 | 105,300 | 0.000315 | 2,405 | 2,192 |

The fixed slice update made 464,335 expansions and 2,718,266 target
calls. The two NUTS updates used 1,714,052 and 1,056,412 gradient
evaluations respectively, with 19 and 43 warmup divergences and none
after warmup. With a common 12.51 s fit cap, diagonal NUTS retained
6,900 draws per chain (exponent bulk ESS 21,746), raw MH 40,000 (11,671)
and slice 2,000 (7,918). Warmup costs matter for short fits.

In a second **full-sweep** run we reversed the order of ordinary MH,
slice and unit NUTS. Each exactly reproduced its earlier scalar series
for all four seeds. At 59.64, 107.81 and 100.67 production seconds, their
timings were within 1% of the originals. Adding diagonal NUTS gave
153.1 outside rate, 144.2 exponent and 45.4 mean-date bulk ESS/s in
92.76 s. This fit had 72 warmup divergences and **one production
divergence** at sweep 7,433 in chain 1. The step sizes were 0.477–0.659.
For the indicator of 22 → 83, R-hat was still 1.657. Tuning a continuous
block alone did little for the disputed transmission.

### Replacing the risk step after improving the histories

All five fits used linked groups, 100 attempted reversals, early and late
starts, 5,000 initialization attempts, 2,000 warmup sweeps and 8,000
production sweeps per chain. The four specialized methods used the same
conditional evaluator. The ordinary update used the package likelihood.
This final comparison at `8449df4` increased the target acceptance
probability for diagonal NUTS to 0.9. The last four columns give bulk
ESS per **production second**.

| Risk update | Production s | Fit s | Exponent | Removal | Outside rate | Mean infection date |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ordinary MH | 64.96 | 89.45 | 27.7 | 30.5 | 23.5 | 64.2 |
| Specialized raw MH | 69.81 | 94.97 | 25.7 | 28.4 | 21.9 | 59.8 |
| Transformed MH | 72.23 | 98.04 | 27.4 | 36.1 | 27.0 | 63.9 |
| Slice | 112.03 | 147.54 | 151.1 | 205.0 | 134.6 | 43.1 |
| Diagonal NUTS | 100.35 | 132.68 | 156.3 | 178.3 | 121.9 | 43.7 |

At the common **89.45 s fit cap**, ordinary MH, transformed MH, slice
and diagonal NUTS retained 8,000, 7,100, 3,900 and 4,600 draws per chain.
The exponent had bulk ESS 1,797, 1,732, 7,870 and 8,998, respectively.
For mean date these estimates were 4,174, 4,043, 2,093 and 2,514. Slice
is an attractive gradient-free choice for the risk block in this example.
The specialized rates include rebuilding the conditional. They do not
predict how expensive slice sampling will be for a general risk function.

Slice used 552,350 target evaluations and 100,286 expansions in production.
NUTS used 249,702 gradient evaluations, with mean tree depth 2.66, maximum
5 and final step sizes 0.330–0.513. There were 27 warmup divergences and
none in production. A divergence in the earlier run and a change in the
event strategy and starts preclude crediting the tuning change alone.

At equal sweeps, exponent means ranged from 3.8001 (transformed MH,
MCSE 0.00289) to 3.8114 (ordinary MH, MCSE 0.00313). The slice and
NUTS means were 3.8021 and 3.8028, each with MCSE about 0.001. The
ordinary estimate is high compared with both and the longer reversal
fit. The raw and ordinary updates use paired streams. Their agreement
is a check on the evaluator and gives no independent replication.

For the order of 22 and 83, the five estimates ranged from 0.4106
to 0.4182 with MCSEs of 0.0044 to 0.0046. All five methods gave
individual date R-hats below 1.005 at the common fit cap. The largest
source distance ranged from 0.076 to 0.114. At equal sweeps, each
method's estimable source indicators all had R-hat below 1.006. The
history improvement survived replacing the continuous block.

## PhyloILM

The notebook simulation produced 90 finite infections. Delayed detection
missed 13, so 77 have finite dates in the fitted histories. The initial
case is separate. The outside hazard is identically zero, so the displayed
ϵ parameter samples only its prior. No step in this comparison can add
the missing infections.

Each fit used four 5,000-sweep chains with 5,000 initialization attempts
and 1,000 warmup sweeps. The first two rows propose risk and substitution
parameters jointly. All subsequent rows use separate parameter decisions.
Movement below counts individual **infection**
dates between adjacent retained draws. The last two columns summarize
R-hat across those 77 dates. The substitution model is JC69.

| Update | Production s | Dates moved | Mean date R-hat | λ R-hat | Median date R-hat | Dates above 1.01 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Five batches | 149.48 | 0.14% | 1.866 | 1.319 | 2.175 | 77 |
| Twenty batches | 546.48 | 7.81% | 1.542 | 1.497 | 1.327 | 76 |
| Twenty, split risk and λ | 554.07 | 7.10% | 1.333 | 1.304 | 1.367 | 77 |
| Linked, five sequence batches | 165.74 | 0.18% | 1.535 | 1.423 | 1.921 | 77 |
| Add a 0.5 infection window | 163.83 | 16.28% | 1.163 | 1.072 | 1.270 | 77 |
| Also try four parents | 188.16 | 17.29% | 1.093 | 1.075 | 1.271 | 77 |
| Also try 80 reversals | 210.99 | 30.33% | 1.172 | 1.018 | 1.033 | 64 |
| Same with ten sequence batches | 322.91 | 48.25% | 1.186 | 1.030 | 1.019 | 50 |

The five-batch fit had no event change on 99.19% of production sweeps.
The five-batch proposal accepted 130 of 80,000 attempts. In the earlier
scale check, lowering σ from 1 to 0.15 reduced the no-change fraction
to 62.01% but left mean-date R-hat at 1.706 and λ R-hat at 1.580.
At twenty batches, joint proposals changed both parameters together
973 times in 16,000 production sweeps. Separate decisions gave 3,341
risk changes and 5,302 substitution changes. The two updates improved
these block counts while individual histories remained poorly mixed.

With linked updates every finite removal moved, while infection times
still barely changed. The [random window](sir_times.md) limited proposed
changes in branch lengths. Joint reversals let a child and parent trade
places while retaining the branch dates. With four parent proposals the
median individual infection-date bulk ESS per second rose from 0.061 to
0.694 with reversals and to 0.872 with ten sequence batches. These rates
are tentative given the disagreement.

With four parent proposals alone, 52 of 77 recipients had a maximum
between-chain total variation distance above 0.5. Reversals reduced the
count to one, then zero with ten batches. Even then, 101 of 234 estimable
source indicators exceeded R-hat 1.01. We screened each source seen in at
least 5% of any chain. The worst was 57 → 26, with R-hat 1.490. A further
three screened sources were constant. The original five-batch run had 36
indicators that never changed in any chain and differed between chains.

At the common 224.77 s fit budget, five batches, four parents with a
window and four parents with a window and reversals retained 4,000,
2,900 and 2,500 draws per chain. The respective mean-date R-hats were
1.866, 1.190 and 1.246, with estimated bulk ESS 6, 20 and 12. The window
and reversals improved agreement on many individual dates and sources.
The average infection time remains a problem. The apparent central 95%
interval for λ with ten batches and reversals was 0.425–0.489. Poor mixing
and incomplete ascertainment both limit interpretation.

At that same fit cap, 51 recipients still had a maximum source distance
above 0.5 with the window and four parents. Adding reversals reduced
the count to four with five infection batches and three with ten batches.
The latter two fits had 71 and 69 individual date R-hats above 1.01.
The extra batches were expensive enough that their equal-sweep advantage
for the median date R-hat disappeared at equal cost (1.036 versus 1.044).

### Proposing an infection date and its source together

The [guided benchmark](guided.md) draws alternative dates and sources
from the conditional epidemic distribution, then uses sequence data
to choose among them and the current pair. The final check uses the full
sequence likelihood. This experiment requires the specific SIR and JC69
setup described in the derivation.

In a pilot at `e323b9c` with 1,000 sweeps per chain, eight selections
from pools of 128 gave mean-date R-hat 1.045 and estimated bulk ESS 105
in 106.54 production seconds. The comparison using windows, reversals and
four parent proposals alone gave 1.547 and 7 in 42.25 seconds. At a fit
budget of 89.69 seconds the guided sampler retained only 180 sweeps per
chain and mean-date R-hat was 1.255. Each selected change in this pilot
needed a full sequence evaluation.

For a longer comparison at `8449df4`, one full likelihood ratio corrected
the entire path of eight selections. The two fits used the same initial
states and 5,000 attempts per chain. Each ran for 10,000 sweeps with 2,000
warmup sweeps. The table reports diagnostics for the mean infection date.
The first row already uses the window, 80 reversals and four single-parent
proposals.

| Update | Production s | Mean | R-hat | Bulk ESS | Tail ESS | MCSE | Bulk/s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Reversals | 421.37 | 24.448 | 1.0975 | 36 | 172 | 0.01237 | 0.085 |
| Add the guided path | 741.89 | 24.449 | 1.0083 | 589 | 1,212 | 0.00361 | 0.793 |

The guide made 32,334,592 local scores. There were 300,176 full sequence
evaluations across all blocks, compared with 268,329 for the first row.
Allocated memory rose from 7.21 to 10.44 MB per sweep. The largest
absolute difference between the local log sequence changes along a
path and the full sequence log ratio was 1.61 × 10⁻¹¹ or less.
We kept the correction on every proposed path.

At the same **563.38 s fit budget** the guide retained 3,600 sweeps per
chain and gave mean-date R-hat 1.0385 with bulk ESS 240. For λ the guided
update gave R-hat 1.043 and bulk ESS 157 at this budget, compared with
1.020 and 234 for the full 8,000 draws per chain without guidance.
Even at 8,000 draws per chain with guidance, λ had R-hat 1.018 and
bulk ESS 379 (0.51 per second, versus 0.56 without guidance).

The individual results strengthen the case for continuing this experiment.
At equal sweeps, **8 of 77 dates** had R-hat above 1.01 with the guide,
compared with 47 without it. The worst date R-hat fell from 1.492 to
1.051 (person 54). Median bulk ESS per production second across dates
rose from 0.73 to 1.70. In the source screen, 60 of 225 estimable
indicators exceeded 1.01 without guidance and none of 216 did with
guidance. Three more were constant in each fit. The largest distance
between source distributions fell from 0.438 to 0.107.

At the common fit cap, 25 dates still exceeded 1.01 with guidance and
the maximum source distance was 0.197. The estimated probability of
57 → 26 at equal sweeps was 0.987 (MCSE 0.0076) without guidance and
0.953 (0.0059) with guidance. The difference is large compared with the
reported errors. One or both fits may still underestimate uncertainty.
This limits interpretation of individual links even though the mean
infection dates agree. The guided update remains a benchmark.

### A fully observed control

We simulated independent reporting delays uniform on (0, 0.005) for
infections and (0, 2.5) for removals, with the same bounds in the fit.
The first generated epidemic had all 90 finite infections observed.
We omitted the unused outside parameter. The very narrow infection
windows and more complete follow-up make this an easier dating problem.
The simulated λ was 0.5.

With five linked sequence batches, increasing parent proposals from one
to four gave λ R-hats of 1.036 and 1.002, with bulk ESS 81 and 2,705 in
191.78 and 220.48 production seconds. The four-proposal estimate was
0.4942 (0.4661–0.5235), with mean-date R-hat 1.000 and bulk ESS 11,583.
Yet 14 of 90 recipients had virtually disjoint empirical source
distributions between at least two chains (distance above 0.99). Of 216
screened source indicators, 26 were constant within chains and differed
across them. A plausible substitution rate does not validate the network.

### Exchanging children when dates are nearly fixed

We repeated the control at `8449df4` with the same four starts,
four single-parent proposals and 4,000 retained sweeps per chain. The
additional [parent exchanges](sir_times.md) propose reassigning two or
more children between a source and one of its own children. They keep
all dates fixed. With 16 attempts per sweep, production time increased
from 226.22 to 373.88 s. The number of recipients with a maximum source
distance above 0.99 fell from 14 to zero. There were no more indicators
that stayed constant within chains and differed between them.

For 31 and 74, two chains had kept sources 10 and 32 respectively and
the others the opposite assignment throughout production. With the
exchanges there were 679 switches directly between these two assignments
in adjacent retained draws, with R-hat 1.009 and bulk ESS 1,190 for the
first pattern. Recipients 46 and 73 tell a different story. With single
moves, each chain assigned both recipients to 6 or both to 95 throughout.
After adding exchanges neither joint assignment appeared in production.
The most frequent source for each was now 48 in all chains. These cases
were selected after seeing the original control.

The exchange fit still had **109 of 201 estimable source indicators**
above 1.01. The largest source distance was 0.433 (recipient 4).
At the common 326.85 s fit budget it was 0.776 with 2,000 retained
sweeps per chain, compared with 1.0 in the single-move control.

The two λ means were 0.49424 and 0.48843 with MCSEs 0.000281 and
0.000275. Their R-hats were 1.0020 and 1.0016. Even accounting for
the reuse of starting states, the difference is too large to trust
these errors as measures of overall uncertainty. The joint log posterior
had R-hat 1.169 with single moves and 1.018 with exchanges. Both λ
intervals included 0.5. Neither fit establishes recovery of the network.

## Field examples

These [starting-scale checks](field.md) use four matched starts and a 50%
warmup at `a84fd18`. The first count pools the first 100 risk updates in
each chain. The later percentage uses production sweeps only. The settings
change the risk proposal, leaving the event strategy and parent treatment
fixed within each example.

### Hagelloch

Each chain had 2,500 initialization attempts and 5,000 sweeps. β is the
distance exponent. The last column is the range of chain means of the
finite external acquisition count.

| Risk proposal | Production s | First 400 changes | Later changes | β R-hat | Outside count R-hat | Mean outside count |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Raw MH | 76.66 | 22 | 7.44% | 2.220 | 1.903 | 6.7–38.2 |
| Pilot, adaptive | 75.06 | 165 | 1.09% | 1.508 | 1.082 | 7.6–9.6 |
| Pilot, fixed | 77.88 | 165 | 18.57% | 1.437 | 1.269 | 7.0–25.6 |
| Pilot, larger ridge | 74.74 | 165 | 1.08% | 1.374 | 1.087 | 7.5–8.4 |
| Scaled logits | 79.05 | 57 | 2.65% | 2.413 | 1.447 | 8.6–16.1 |
| Log scale | 78.83 | 58 | 2.84% | 1.760 | 1.624 | 6.2–14.2 |
| Log intensity at the reference distance | 76.27 | 63 | 4.59% | 2.116 | 1.876 | 7.8–37.0 |

Pilot standard deviations in risk order were (0.0005, 0.8, 0.12, 0.003,
0.03, 0.006, 0.006). The larger ridge added 5% of that initial covariance
in place of the default factor 10⁻⁶. Neither that change nor holding the
proposal fixed resolved the disagreement. No estimate of β reached ten
bulk effective draws.

The reference distance was 109.34, the median nonzero inter-household
distance. With the new coordinates one chain retained high decay and many
outside introductions. Another changed partway through production. The
within-chain correlations between ϵ and outside counts ranged from 0.53
to 0.88, and those between β and outside counts ranged from 0.02 to 0.84.
R-hat for ϵ was 2.504. The mean infection date looked much steadier,
with R-hat 1.034. These short runs cannot establish multiple modes.

### Tomato

Each chain used 1,500 initialization attempts and 800 sweeps. The
natural-scale pilot started with standard deviations (0.0002, 0.10).

| Risk proposal | Production s | First 400 changes | Later changes | Scale R-hat | Decay R-hat | Mean date R-hat |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Raw MH | 93.66 | 2 | 11.88% | 1.386 | 1.959 | 1.229 |
| Pilot, adaptive | 94.52 | 221 | 21.38% | 1.044 | 1.041 | 1.092 |
| Log coordinates | 93.98 | 46 | 29.81% | 1.053 | 1.030 | 1.204 |

At a 228.06 s total fit budget, the pilot and log-coordinate versions
retained 384 draws per chain. The respective mean-date R-hats were
1.079 and 1.215, compared with 1.229 in 400 draws per chain for raw MH.
The pilot addressed startup. The short chains still disagreed on timing.
These checks do not evaluate convergence in either full field notebook.

## How to read these measurements

Julia 1.13.5 ran on a shared Intel Xeon Gold 5118 host, one pinned CPU,
one Julia thread, BLAS set to one, and four serial chains. Each production
clock includes storage and garbage collection. Fit seconds also include
the four initializations and warmups. Data generation, preflight, copies,
exports and summaries are excluded. Each configuration reused its suite's
starting states and RNG streams. Algorithms consume different amounts of
randomness. Wall-time prefixes use complete measured chunks. Treat small
differences between single timing passes cautiously.

The primary TN comparison used `519c356`, followed by the pair and
wider-start checks at `f3cf994`. The first two PhyloILM comparisons used
`0724a9e`. The initial state is row 1. All diagnostics
here start at row `warmup + 2` without thinning. Separate historical
runs at `e88fda4` reproduced the two saved SIR notebook tables at their
displayed precision using the original row convention and thinning. On
the same continuous scalar draws, Julia's MCMCDiagnosticTools and ArviZ
Stats 1.3.3 agreed to within 5 × 10⁻¹⁵ for R-hat, 5 × 10⁻¹⁰ for ESS
and 7.5 × 10⁻¹⁴ for MCSE. Tail ESS for a tied no-change indicator could
be undefined in Julia when ArviZ returned a value.

The new comparisons include the observed removal of the initial case,
which the historical initialization omitted. They also use the corrected
adaptation schedule and freeze proposals after warmup. The historical
chains diagnose the earlier workflow. Only within-experiment comparisons
isolate the effects of the different updates.

As a further [score check](verify_scores.jl) on the 12 configurations at
`8449df4` in the longer TN, combined risk, guided PhyloILM and exchange
control comparisons, we took 200 evenly spaced production draws from
each of the 48 chains. We integrated each pair's exposure interval
directly, checked source eligibility and observation bounds and rebuilt
the phylogeny for each sequence evaluation. All 9,600 saved joint
scores agreed within 4.2 × 10⁻¹⁰ log units. This checks the stored
target values independently of the incremental epidemic calculation.
It does not establish detailed balance or diagnose missed histories.
