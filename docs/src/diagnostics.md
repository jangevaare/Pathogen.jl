# How much can I trust the estimate?

Suppose four chains agree on the average infection date. Two chains
always put A first. Two always put B first. Combining the draws gives
a seemingly reasonable probability of one half. The same answer could
have come entirely from your choice of starting histories.

**Mixing** describes how readily a chain moves between the possibilities
supported by the model and data. Check it for each quantity you intend to report.

## Why order can be hard

C starts infectious. There are two known acquisition dates and two
possible orders of A and B. The evidence treats A and B the same. C
contributes rate 1 to each. The earlier case contributes rate 99 to
the later one. No one recovers. There is no outside pressure.

With A first, B has a 99% chance of acquiring from A and a 1% chance
of acquiring from C. The two histories have probabilities 49.5% and
0.5% after accounting for order. With B first, these probabilities
are reversed in direction. See the [enumeration](../examples/attribution/attribution.ipynb).

```@raw html
<div class="pg-lab" data-activity="order"></div>
```

These curves show probabilities across repeated runs of **two teaching
rules**. Each starts with A first. After redrawing the later person's
parent, the first rule changes the order only if C infected both. In
that case it draws a new order with a fair coin. The second rule also
allows the two dates and a direct transmission to reverse together
with probability one half. Symmetry makes both changes valid here.
In a fitted model a [reversal](operators.md) can fail because a child
would lose a possible source, the dates conflict with reports or the
genetic evidence changes.

### A correct answer from four stuck chains

A **trace** shows the value of an answer at each sweep. Here the line
is high when A came first and low when B did. The four rows represent
separate chains. We fix the rate from the earlier case at 99.

```@raw html
<div class="pg-lab" data-activity="traces"></div>
```

Try starting all four chains with A first. Then switch on reversals.
Scrubbing through the sweeps replays the same draws. **New draws**
changes the random numbers.

With separate updates, the chance of switching the order is only
0.005 each sweep. At least one switch **somewhere** in four chains
of 50 sweeps may seem a low bar. Even so, the chance that all four
stay put is ``0.995^{200}``, about 37%. The first display illustrates
this outcome. Two chains start with each order. Their pooled answer
stays at 50% because of the starting choices alone.

### How much information is in 20,000 draws?

Let ``p=99/100`` be the chance of a direct transmission. For the first
rule, the probability of having A first at sweep ``n`` is
``(1+p^n)/2``. That includes runs which switched away from this order
and came back. Starting with draws already distributed according to
the target, the correlation of the order indicator with its value
``k`` steps later is ``p^k``. Accounting for all these correlations gives
a long-run variance multiplier of ``(1+p)/(1-p)=199``. For this question
20,000 draws provide about as much information as 100 independent draws.
If you repeated this experiment with independent random seeds, the
estimated probability of A coming first would have a standard deviation
of about five percentage points. The second rule gives independent orders
in this symmetric example.

Run four chains of the first rule. Two begin in each order. We use a
stable random stream for this teaching example.

```@example check
using StableRNGs, Statistics
import MCMCDiagnosticTools as Diagnostics

function orders(rng, p, n)
    x = zeros(n, 4)
    for chain in 1:4
        first_A = isodd(chain)
        for t in 1:n
            if rand(rng) >= p
                first_A = rand(rng, Bool)
            end
            x[t, chain] = first_A
        end
    end
    return x
end
x = orders(StableRNG(307), 0.99, 5000)
(mean=mean(x), by_chain=vec(mean(x; dims=1)))
```

Each column is one chain. An **indicator** takes value 1 if the
statement is true and 0 otherwise. Its mean estimates the probability
of that statement.

```@example check
diagnostic = Diagnostics.ess_rhat(x; kind=:bulk)
se = Diagnostics.mcse(x; kind=mean)
(rhat=diagnostic.rhat, effective_draws=diagnostic.ess, mcse=se)
```

The numbers vary across realizations of this exercise. The exact
correlation calculation tells us to expect a Monte Carlo standard
error of roughly five percentage points.

## Read the diagnostic table

| Quantity | What it tells you | A reason to investigate |
|:--|:--|:--|
| Trace | The value on each sweep of each chain | A trend, long flat sections or groups of chains that never meet |
| Split R̂ | How much variation differs within and between chains, including the two halves of each chain | Appreciably above 1, even if the overall mean looks plausible |
| Bulk effective sample size (ESS) | How much information correlated draws give about the main body of the distribution | Few effective draws despite many sweeps |
| Tail ESS | Information about the lower and upper extremes of a continuous distribution | Too few effective draws to quote reliable interval endpoints |
| Monte Carlo standard error (MCSE) | Estimated error in a numerical summary due to a finite run | Large enough to alter a conclusion or the reported precision |
| Credible interval | The range containing a stated share of the posterior, conditional on model, data and priors | Very sensitive to assumptions about attendance, delays or external pressure |

For continuous draws, the notebooks use rank-normalized split R̂,
which compares ranks and also checks differences in spread. For
binary indicators check the bulk statistic and count transitions in
both directions. Tail diagnostics often have little meaning for two
possible values. [Vehtari and colleagues](https://doi.org/10.1214/20-BA1221)
recommend screening with R̂ below 1.01 and at least 400 effective draws
across four chains. The [Stan guide](https://mc-stan.org/learn-stan/diagnostics-warnings.html)
suggests a bulk ESS over 100 times the number of chains. Treat those as
starting checks. Compare the estimates from each chain. Verify that
each can leave a plausible explanation and return to it. The desired
precision may require many more draws.

- For an independent estimate of a probability near one half, about
  2,500 effective draws give a standard error near 0.01. Estimate MCSE
  directly from your chains. A chain that never reached a plausible
  explanation can make its own error look reassuringly small.
- A constant may be a pinned date, an exact [conditional calculation](estimation.md),
  an event too rare to see or a sampler that cannot move. Undefined R̂
  or ESS needs an explanation.
- Separate the probability of an episode from the date **given** that
  episode. Keep missing dates on their original sweeps. For the mean
  date, let ``I`` indicate occurrence and set ``Y`` to the date on
  occurrence and zero otherwise. The estimate is ``\bar Y/\bar I``.
  With enough occurrences, estimate MCSE from the series
  ``(Y-\hat\mu I)/\bar I``, where ``\hat\mu`` is this ratio. Dropping
  nonoccurrence rows before computing a time-series error changes
  the spacing. With zero occurrences the date is undefined.
- A chain can mix extremely well around the wrong scientific model.
  Check sensitivity to the observation process, priors and the
  definition of external introductions. For a check of the whole
  process, take parameter draws from the fit, keep the study's starting
  conditions and simulate fresh epidemic histories and observations
  under the same surveillance design. Compare timing, case counts and
  household clustering with the records. Repeating only the observation
  step on a fitted history checks a narrower part of the model.

## Would it help to focus on one pair?

A tracing team wants to know whether A or B became infected first.
A sampler that picks a random transmission can spend most of its time
on other people. What happens if we keep the usual updates and spend
extra time on this pair?

Consider five separate groups of three.
In each group C starts infectious. A and B start susceptible and test
positive at the only visit, 1.6 days later. These tests are perfect.
There are no recoveries or introductions. This fixes **how many** events
occurred, so a sampler for dates and sources is sufficient. The two
dates can vary freely, unlike the two known dates in the teaching
example above.

C contributes a rate of 1 per day to each person. Once infected, A or B
adds 99 per day to the other. The new total rate is 100 per day,
equivalent to a mean wait of just 14.4 minutes if exposure continues.
This is a deliberately extreme example. By symmetry the probability of
A coming first is exactly 50%.

In every sweep we updated one randomly selected date and redrew all
parents. We added the following moves between those two steps. Each row
used four differently initialized chains and about 22 seconds of sampling
and extraction in total.

| Extra updates | R̂ for A’s date | R̂ for order | Chance A came first | MCSE for that chance |
|:--|--:|--:|--:|--:|
| None | 2.2976 | 1.0238 | 50.2% | 4.84 percentage points |
| Shift two linked dates together | 1.0016 | 1.0469 | 47.8% | 6.00 points |
| Shift and allow changes to the gap | 1.0018 | 1.0045 | 49.1% | 1.22 points |
| Shift and try reversing a transmission | 1.0007 | 1.0005 | 50.2% | 0.47 points |
| Shift and reverse, plus extra attempts for A and B | 1.0001 | 1.0000 | 49.9% | 0.075 points |

Look at the second row. The chains agreed on A’s date yet struggled
to agree on order. Shifting both dates together preserves which
person came first. A reversal can change both the order and the direction
of transmission. The last row concentrated extra work on the tracing
team’s question. For a second pair the MCSE for order rose slightly,
from 0.47 to 0.50 percentage points.

In the full run for the last row, A and B switched order on about 89%
of consecutive sweeps. An A-first sweep was often followed by a B-first
sweep. This **negative correlation** can make the average more precise
than an average of equally many independent draws. Effective sample
size can then exceed the draw count. Inspect other quantities too. An
almost regular alternation need not explore much else.

### What if A and B have less contact with one another?

We reduced the extra rate from 99 to 2 per day. C could now plausibly
have infected both people, and the dates could fall further apart.
With only the individual date and source updates, R̂ was 1.0014 for A’s
date and 1.0003 for order. With about 12 seconds per schedule, the MCSE
for order was 0.91 percentage points with those updates, 0.53 with
shifts and reversals, and 0.14 with extra attempts on this pair.
The benefit depends on the strength of the link and the pair of interest.

!!! note "What changed in each sweep"
    We used a TNILM with an SI course. C, A and B in the first group
    have indices 1, 2 and 3. The last row used these moves in order.

    ```julia
    moves = (EventTimeGibbs(), LinkedShift(), ReverseTransmission(),
             PairTimeMove(:translate; linked=true, pair=(2,3)),
             ReverseTransmission(pair=(2,3)), ResampleSources())
    ```

    The third row used `LinkedShift()` and
    `PairTimeMove(:gap; linked=true, width=3/(1+r))` between the
    individual date and source updates, where `r` is the extra rate.
    All rows discarded 1,800 warmup sweeps per chain. We used the
    measured time per draw to choose comparable prefixes within each
    scenario. A larger R̂ makes MCSE itself less reliable. See the
    [run settings and seeds](https://github.com/jangevaare/Pathogen.jl/pull/63).
    When infection status is uncertain, include an update that can
    change the number of infections as well. The [planner](choosing.md)
    does this for hidden histories with fixed follow-up.

## Can fewer effective draws give a more precise answer?

Return to the [paired swabs](panels.md). Person 60 tested negative
twice, eight days apart. Their partner tested positive at the first
swab and negative at the second. Did person 60 go through a positive
period between swabs? There are two ways to use saved draws.

1. Count how often the person's sampled path includes a positive period.
   Each draw gives a zero or a one.
2. Hold the partner's history and the rates fixed. Calculate the
   probability of a positive period over all compatible paths for this
   person. Average those probabilities. This is the `:conditional`
   estimator.

The reference probability for **this person** is **5.49%** under the
prior with mean 0.02 per day. The records from all 39 households help
estimate the common rate. The two schedules each
try eight randomly chosen path updates per rate draw. The forward
update proposes a path from exposure and uses the second swab and
the effects on the partner when deciding whether to keep it. The
conditional update also uses this evidence to construct the path.
Both target the same distribution. Either can use either estimator.

| Path update | What we averaged | Estimate | MCSE in percentage points | Bulk ESS per second |
|:--|:--|--:|--:|--:|
| Forward | Zeros and ones | 5.71% | 0.45 | 83 |
| Forward | Conditional probabilities | 5.52% | 0.12 | 58 |
| Conditional | Zeros and ones | 5.18% | 0.34 | 129 |
| Conditional | Conditional probabilities | 5.41% | 0.08 | 55 |

The last row has the fewest effective draws per second and the
smallest Monte Carlo error. Each probability varies much less than a
zero or a one. **Compare MCSE at similar cost when the estimator changes.**
The data and model uncertainty stay the same. Changing the prior in
this example moved the answer far more than the estimated sampling errors.

We used four chains from dispersed rates. The comparison uses about
32.6 seconds of sampling and extraction on one CPU, excluding compilation,
setup and warmup. The time for a prefix of a run is estimated from
the time per draw over the full run. For the sampled indicators we
timed one pass over every sweep to extract the rate, occurrence of a
positive period, day-four status and partner link together. For the
conditional estimates we timed both probabilities together every
eighth sweep. R̂ ranged from 1.0008 to 1.0024 across the four rows.

These timings come from [the development comparison](https://github.com/jangevaare/Pathogen.jl/pull/63)
on Julia 1.13.5 at commit `7b7a79e`, with seed 801. They cover one
household pattern. Repeat the comparison on your own study.

## When the dates agree and the order does not

In the [transmission network notebook](../examples/sir/sir.ipynb), case 83
was reported before case 22. Could case 22 have acquired infection first?
Reporting delays allow either order. The answer matters if we want to
assess whether 22 infected 83.

Read across each row. The four percentages describe the same question
in four chains from different starting histories. They should be close
when sampling has worked well. Here *mean date* averages the infection
dates of the 99 cases with a finite infection report in each draw.
We use a separate R̂ for the order of the two cases.

| Method for the dates | Percentage of draws with 22 first by chain | Mean date R̂ | Order R̂ |
|:--|:--|--:|--:|
| Conditional dates with linked shifts | 25%, 71%, 34%, 17% | 1.0014 | 1.3097 |
| Add 100 reversal attempts per sweep | 41%, 42%, 41%, 41% | 1.0005 | 1.0000 |

The linked shifts can move an entire group earlier or later while keeping
its internal order. A [reversal](operators.md) can change the order and
the source together. With reversals the two possible transmission
directions each had R̂ close to 1.00, compared with 1.31 and 1.30 before.
This checks agreement about the two links. **Going first does not imply
causing the second infection.** In some histories neither infected
the other.

### Can it go the other way?

In the [sequence notebook](../examples/phylo/phylo.ipynb) we chose a
nearby pair whose reports differed by less than two days. With 15
batches of dates, three chains **always** put 35 first and one **always**
put 82 first. Adding linked moves and extra attempts for this pair
(`strategy=:focused`) gave 5,853 changes in order across four chains.
That sounds encouraging. Look at the other questions.

- The four chains put case 35 first in 72%, 78%, 85% and 70% of draws.
  Order R̂ was 1.020.
- The infection dates of 35 and 82 each had R̂ above 1.34. The molecular
  clock had R̂ of 1.056. It governs how quickly sequences change along
  each branch of the [genealogy](genetics.md). A shorter branch in days
  can give the same expected number of changes with a faster clock.

What about a longer run? With four fresh starts, 6,000 warmup sweeps
and 24,000 further sweeps per chain, the order changed 42,786 times.
The four chains put case 35 first in 76%, 80%, 77% and 75% of draws.
R̂ fell to 1.012 for order. It was still 1.087 for each of the two
dates and 1.051 for the clock. The distance exponent had R̂ of 1.005.
We would still withhold pooled estimates for the dates and clock.
**Extra work on one pair did not resolve the timing of the outbreak.**

These are fresh comparisons on two simulated populations of 100.
For the short comparisons, we measured how long it took to sample and
extract the answers. We used the average time per draw to select the
first part of each run at a common cost. The budgets per method across
all four chains were about 130 seconds without sequences and 263 with
sequences. Both exclude setup and warmup.
The [full results](https://github.com/jangevaare/Pathogen.jl/pull/63)
specify the lengths, seeds and versions. The saved notebook plots use
different runs.

### Check your own chains

For retained networks, also [compare introductions and parent assignments](transmission-pilots.md).

After running the network notebook, use its `order_plan`. In the
sequence notebook use `pair_plan` instead. Both put the order question
first. This code reads the histories you have saved. To change **how**
you sample new histories, pass your plan to `iterate!` when fitting.

```julia
using Statistics
answers = question_draws(mcmc, order_plan; burnin=warmup+1)
order_rows = sort(answers[answers.index .== 1, :], [:chain, :sweep])
@assert !any(ismissing, order_rows.value)
combine(groupby(order_rows, :chain),
        :value => mean => :probability_first,
        :value => (x -> count(!iszero, diff(x))) => :changes)
```

Here both people have an episode in every draw. With uncertain case
status, first check [how often both episodes occurred](estimation.md).
An absent episode makes the order undefined. Treating a missing value
as a zero would count it as evidence for the opposite order.

## Compare fits

Choose several starting histories that disagree about important events.
Keep the data, fitted model, warmup policy and computer resources
comparable. Use the same time budget, or compare MCSE and effective
samples **per second** for each question. Include the cost of computing
the estimate. Separate compilation, initialization, warmup, sampling
and extraction where possible.

Use `move_diagnostics(fit)` to count attempts, infeasible moves, accepted
proposals and actual changes. A Gibbs draw can repeat the old value.
A rejected proposal can still leave a new draw of the sources after
a marginalized step. Acceptance alone says little about the order or
source questions. See [which updates to try](choosing.md).

In the [notebooks](examples.md), plots use a subset of sweeps. Diagnostics
use all retained draws. On a fit saved every sweep, `burnin=b+1` skips
initialization and `b` warmup sweeps. Each chain's first retained value
then has row index `b+2`. When recording less often, check the actual
saved sweep numbers.

For example, return to the [first outbreak](start.md). Use the
[documentation project](examples.md) to make the diagnostics package
available. The following code uses that example's `fit` and 100 warmup
sweeps. It pairs each
draw with its original chain and sweep number. Check that the chains
have the same saved sweeps before making a matrix.

```julia
import MCMCDiagnosticTools as Diagnostics
samples = history_draws(fit, 1; burnin=101)
rows = groupby(sort(samples, [:chain, :sweep]), :chain)
sweeps = first(rows).sweep
@assert all(r -> r.sweep == sweeps, rows)
ever = hcat([Float64.(r.acquired) for r in rows]...)
Diagnostics.ess_rhat(ever; kind=:bulk)
```

In several notebooks, the local helper `by_draw` builds a similar
matrix. Add a named matrix to the notebook's `series` to include a new
quantity in the table. For a date that can be absent, keep track of
occurrence on the original sweeps.

The notebooks time setup and sampling across four serial chains.
Sampling includes warmup. Compilation can affect both timers. Use
[MCMCDiagnosticTools.jl](https://turinglang.org/MCMCDiagnosticTools.jl/stable/)
on named quantities from your own study.
