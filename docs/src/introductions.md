# How many times did infection enter the group?

Two patients have similar sequences. Did each acquire infection from
outside the group? Could one earlier case have infected both?

In the [30-case example](reconstruction.md), changing an assumption about
the common ancestor left two chains favouring one introduction and two
favouring three. A change of source for a single case could make the
rest of the tree fit poorly. There may be a better way to move between
the two explanations.

We will build a small example where we can check every answer. Then
we will add one step to an existing schedule using [`apply_move`](operators.md).
The [Julia code](../examples/dates-and-parents/origins.jl) lives with
the example. This particular step assumes one acquisition per person
and a positive, unknown clock. For a built-in move that selects pairs
from the current history and can handle repeated episodes, see
[comparing transmission histories](transmission-pilots.md).

## Which trees can explain the samples?

A, B and C acquire infection on days 0.5, 1.5 and 2.5, respectively.
Everyone stays infectious. Only B and C have samples, taken on days
3 and 3.5. Their sequences `AA` and `AC` match at one site and differ
at the other.

A acquired infection outside the group. B has two possible sources
and C has three. This gives **six trees** at the same dates. Look at
two of them.

| Source of B and C | When the sampled lineages separate | Time for independent changes |
|:--|:--|:--|
| Each from outside | The common ancestor on day −2 | 5 + 5.5 = 10.5 days |
| Both from A | When A transmits to B on day 1.5 | 1.5 + 2 = 3.5 days |

A **genetic clock** describes the pace of sequence change. We use
λ for the clock parameter, measured per day. When less
time separates two samples on a tree, a faster clock can help account
for the same differences. This suggests a joint step. When we change
both sources to A, multiply the clock by a fixed number. To go back,
divide by that number. On any other tree this step does nothing.

```@raw html
<div class="pg-lab" data-activity="origins"></div>
```

**Try it.** Click *Keep the clock unchanged*. Now raise the multiplier
to 1.30 and then to 3.00. At the default outside rate we expect the
sources to change on **38.9%, 41.8% and 21.9%** of attempts, respectively,
once the sampler is drawing from the intended distribution. The probability
that A infected both people stays at **21.4%**. You can change that answer
by changing the assumed rate from outside.

These are calculations for this small example. In a fit, also check how
often **each chain** makes the trip in both directions. The percentage
of changes can hide long stretches in one explanation.

## Check all six answers in Julia

Outside infection contributes a rate of 0.56 per susceptible person per
day. A contributes rates of 0.8 to B and 0.4 to C. B contributes 0.1 to C.
We use an unusually fast clock so that a difference can be plausible
with just two sites. Its prior, the distribution we choose before using
the records, is Gamma with shape 2 and scale 0.1 per day.

```@example origin
using Pathogen
include("docs/examples/dates-and-parents/origins.jl")
OriginChoices.six_trees()
```

Here is how the calculation works. The infection dates stay the same.
The time spent at risk is therefore the same for every tree. For each
tree multiply the two source rates by the probability of the sequences,
averaged over the clock. Divide each weight by the sum of all six.

!!! note "Integrate over the clock by hand"
    Let ``d`` be the number of days separating the samples along a tree
    and set ``w=\exp(-λd)``. Under [JC69](genetics.md) with equal base
    frequencies, the probability of observing `AA` and `AC` is
    ``(1+3w)(1-w)/256``. The two sites evolve independently.

    For this Gamma prior, the mean of ``\exp(-λd)`` is
    ``(1+0.1d)^{-2}``. Expanding the product gives the average
    likelihood up to the common factor ``1/256``,

    ```math
    1 + \frac{2}{(1+0.1d)^2} - \frac{3}{(1+0.2d)^2}.
    ```

    Whenever B infected C the lineages separate on day 2.5, leaving
    1.5 days between the samples. When A infected both, use 3.5 days.
    Use 10.5 days for all other trees.

## Check the step in both directions

We fix all three paths. Starting with two outside sources for B and C,
we propose A for both. This one step is a **proposal**. A random
decision determines whether the chain will take it.

```@example origin
fit = OriginChoices.small_example()
move = OriginChoices.SwitchIntroductions(1, (2, 3), 1.3)
d = only(fit.markov_chains).current
candidate, logratio = OriginChoices.alternative(move, fit.problem, d)
back, inverse = OriginChoices.alternative(move, fit.problem, candidate)
@assert back.sources == d.sources && back.parameters.clock ≈ d.parameters.clock
@assert sum(candidate.components) ≈ logtarget(fit, candidate.state)
@assert inverse ≈ -logratio
(towards_A=min(1, exp(logratio)), towards_outside=min(1, exp(inverse)))
```

At a clock of 0.15 the move to A always succeeds. The return from a
clock of 0.195 succeeds about 94% of the time. These chances describe
a specific pair of states, marked by the vertical line in the plot.
The sampler also visits other clock values and other trees.

!!! note "Why the ratio needs the clock multiplier"
    Let ``f(λ)`` be the joint probability density for the clock and
    the tree with both sources outside. Let ``g(λ)`` be the analogous
    density for the tree where A infected both. Both include the rates,
    genetic evidence and prior. Each area gives the probability of the
    corresponding tree.

    A narrow interval of width ``h`` around ``λ`` maps to one of width
    ``c h`` around ``cλ`` for a multiplier ``c>0``. To compare probabilities
    across the intervals, the ratio is ``c\,g(cλ)/f(λ)``. The factor
    ``c`` is the **Jacobian**, the change in width. Use the reciprocal
    for the reverse step. The choice of people is fixed in advance.

    In each direction, the accepted probability per unit of the original
    clock is ``\min(f(λ), c\,g(cλ))``. The plot shades this overlap.
    It uses midpoint integration from 0 to 4 per day in steps of
    0.0005 for the change frequency. The clock prior above 4 has
    probability below ``2\times10^{-16}``. The table of trees uses
    the analytic probabilities.

A schedule needs to reach the other four trees and allow the clock to
vary independently. Here we redraw sources with a genetic correction
and give the clock its own step. These few steps only check
that the schedule runs.

```@example origin
schedule = (ResampleSources(), move, UpdateParameters())
iterate!(fit, 20; moves=schedule)
@assert all(x -> sum(x.components) ≈ logtarget(fit, x.state), only(fit.markov_chains).draws)
move_diagnostics(fit)[:, [:move, :attempts, :changed]]
```

## Return to the 30 cases

The [screen in the R analysis](reconstruction.md) identified cases
6, 19 and 23 as possible introductions. In the Julia sensitivity
analysis with a common ancestor on day −4, two chains kept both 6 and
23 as introductions. In the other two, case 19 infected both. Those
choices also led to different clock estimates.

We used that disagreement to design a step for a **new run**. We fixed
the three labels and a clock multiplier of 1.3 before running it.
The multiplier approximates the ratio of clock estimates in the two
groups of chains. This is an exploratory choice. The step changes only
the proposed sources of 6 and 23 and the clock. The source of case 19
can vary through the regular updates. All the dates and links must still
be possible, and we score the full tree each time.

### What could one step do?

We used the same seed and the same first 15,000 sweeps as in the
sensitivity analysis. Each chain then tried this step once. We gave
it 1,499 further warmup sweeps before recording every fifteenth sweep.
You can repeat the comparison from the repository root.

```julia
using Pathogen
include("docs/examples/dates-and-parents/reconstruct.jl")
include("docs/examples/dates-and-parents/origins.jl")
fit = DatesAndParents.build(; root=-4.0, seed=1607)
ordinary = DatesAndParents.moves()
joint = OriginChoices.SwitchIntroductions(19, (6,23), 1.3)

iterate!(fit, 15_000; moves=ordinary, save_every=0)
entries(f) = [count(link -> isnothing(link.source), c.current.sources)
              for c in f.markov_chains]
before = entries(fit)
iterate!(fit, 1; moves=(joint,), save_every=0)
@show before entries(fit)
iterate!(fit, 1_499; moves=ordinary, save_every=0)
iterate!(fit, 60_000; moves=ordinary, save_every=15)
draws = DatesAndParents.records(fit)
```

Before the joint step the four chains had 1, 3, 3 and 1 introductions,
respectively. Both chains with one introduction changed to three.
The other two kept their introductions. The log acceptance ratios
at **these four specific histories** were 33.7, −56.5, −116.1 and 32.8,
in chain order. A positive log ratio means certain acceptance. For a negative value we exponentiate it to
get the probability of accepting the change.

All 16,000 saved trees then had three introductions. The average
[JC69 clock parameter](genetics.md) was 0.000112 per day. This is
about 0.000084 expected substitutions per site per day.
The four chains agreed on the clock (R̂ 1.0004). We cannot calculate
a useful R̂ for the count of introductions because it never varied
among saved trees. The clock comparison tells us how well the chains
agreed *within* the three-introduction explanation. It cannot tell us
the posterior odds of that explanation.

### How often would we use it?

For a separate comparison we tried the joint step after every ordinary
sweep from the start. We chose shorter chains based on a timing run.
Keep the setup above, including `joint` and `ordinary`. The counters
in `move_diagnostics` are cumulative. Subtract the warmup readings
to see what happened during sampling.

```julia
fit = DatesAndParents.build(; root=-4.0, seed=3392)
expanded = (ordinary..., joint)
iterate!(fit, 5_400; moves=expanded, save_every=0)
function totals(fit)
    table = move_diagnostics(fit)
    rows = filter(x -> endswith(x.move, "SwitchIntroductions"), table)
    return (attempts=sum(rows.attempts), changes=sum(rows.changed),
            seconds=sum(rows.seconds))
end
warmup = totals(fit)
seconds = @elapsed iterate!(fit, 21_600; moves=expanded, save_every=6)
final = totals(fit)
@show warmup.changes
@show final.changes - warmup.changes
@show final.attempts - warmup.attempts
@show (final.seconds - warmup.seconds) / seconds
draws = DatesAndParents.records(fit)
```

The joint step changed the links and clock twice during warmup.
During sampling it made **zero changes in 86,400 attempts**. Some
attempts returned immediately because the two cases had other parents.
All 14,400 saved trees had three introductions. The cost was substantial.

| What changed in the schedule? | One try in warmup | A try every sweep |
|:--|--:|--:|
| Production sweeps per chain | 60,000 | 21,600 |
| Sampling time across four chains | 663 s | 710 s |
| Time spent on this step during sampling | 0 s | 455 s |
| Clock R̂ | 1.0004 | 1.0013 |
| Effective draws of the clock per second | 10.6 | 4.9 |
| Individual infection dates with R̂ above 1.01 | 0 of 30 | 5 of 30 |

Times exclude warmup and use one Julia thread. [Effective draws](diagnostics.md)
refer to the main body of the distribution. The two comparisons used
different seeds and saved draws at different intervals. The actual cost
of the extra step was about 64% of the second run. The difference in
precision between runs can have other causes too.

## What if a different source appears in the chains?

Could we keep some of the benefit at lower cost? In another run we
tried the step once after every 15 ordinary sweeps. Here one call to
`iterate!` with a single iteration now runs the whole group. The saved
sweep number counts groups.

```julia
fit = DatesAndParents.build(; root=-4.0, seed=9502)
group = (Tuple(Iterators.flatten(ntuple(i -> ordinary, 15)))..., joint)
iterate!(fit, 1_100; moves=group, save_every=0)
warmup = totals(fit)
seconds = @elapsed iterate!(fit, 4_000; moves=group, save_every=1)
final = totals(fit)
draws = DatesAndParents.records(fit)
```

The extra step used 63 of 753 seconds during sampling. It made one
change during warmup and none in 16,000 later attempts. In all
their saved trees, three chains had three introductions. The fourth
chain had **one**.
The clock had R̂ of 1.48. Where did the chains disagree?

Look up the two sources **in the same tree**. A zero in this table
means the case acquired infection from outside the group.

```julia
import DataFrames
function case_parents(draws, person, name)
    rows = filter(:id => ==(person), draws)
    return DataFrames.select(rows, :chain, :sweep, :parent => name)
end

function count_pairs(draws)
    a = case_parents(draws, 6, :source6)
    b = case_parents(draws, 23, :source23)
    pairs = DataFrames.innerjoin(a, b; on=[:chain, :sweep], validate=(true, true))
    by_source = DataFrames.groupby(pairs, [:chain, :source6, :source23])
    DataFrames.combine(by_source, DataFrames.nrow => :trees)
end
count_pairs(draws)
```

| Number of trees by source for 6 and 23 | Chain 1 | Chain 2 | Chain 3 | Chain 4 |
|:--|--:|--:|--:|--:|
| Both from outside | 3,947 | 3,890 | 3,910 | 0 |
| 6 from 27 and 23 from outside | 53 | 110 | 90 | 0 |
| Both from 28 | 0 | 0 | 0 | 4,000 |

Our step can change two introductions to two infections from 19,
or do the reverse. **It has no action when 28 infected both.**
In the fourth chain the step took only 0.01 seconds for all 4,000
attempts. We saved each tree immediately after the step. The step
made no changes, so it saw the same two assignments as in the saved
trees. We do not know the sources at every intervening sweep.

### Try both potential sources

We used this finding to design a follow-up on the same outbreak.
We repeated the first 1,100 groups with the same random streams.
We then added a second move for case 28, allowed 100 more groups for
warmup and fixed this new schedule for sampling.

```julia
fit = DatesAndParents.build(; root=-4.0, seed=9502)
iterate!(fit, 1_100; moves=group, save_every=0)
other = OriginChoices.SwitchIntroductions(28, (6,23), 1.3)
both = (group..., other)
iterate!(fit, 100; moves=both, save_every=0)
warmup = totals(fit)
seconds = @elapsed iterate!(fit, 4_000; moves=both, save_every=1)
final = totals(fit)
count_pairs(DatesAndParents.records(fit))
```

Each step has its own acceptance decision. The second uses the tree and
clock left by the first. We try both in a fixed order even when a step
has nothing to change. Choosing whichever source currently seems more
promising would require accounting for how that choice changes on the
return trip.

At the end of the first 1,100 groups, the fourth chain had one
introduction. At that particular history the move for 19 had no
proposal. The move for 28 had a log acceptance ratio of 70.47 for
making 6 and 23 introductions. We also checked the reverse move,
including the change in clock scale.

During the extra warmup the new step changed the fourth chain once.
All four chains then had three introductions. Here is what happened
during sampling with 4,000 saved trees per chain.

| Result | Try source 19 | Try 19 then 28 |
|:--|--:|--:|
| Introductions in each chain | 3, 3, 3, 1 | 3, 3, 3, 3 |
| R̂ for the clock | 1.482 | 1.0005 |
| R̂ above 1.01 for individual infection dates | 7 of 30 | 0 of 30 |
| Changes by the joint steps | 0 of 16,000 | 0 of 32,000 |
| Time in those steps | 63 s | 152 s |
| Total sampling time | 753 s | 837 s |

In the last column the fourth chain gave 6 and 23 outside sources in
3,924 trees. In the other 76 it assigned 6 to case 27 and 23 to an
outside source. Counts of introductions can agree even when the
individuals concerned change.

## What can we conclude?

We found a way out of the explanation we saw at every saved draw in
one chain over 60,000 sweeps. We saw no return to it in the saved trees
after the change. **These runs cannot tell us the posterior odds
of one introduction versus three.** A small R̂ for the clock only checks
the part of the distribution that the chains visited.

The second potential source came from examining an earlier fit. We
also allowed extra warmup. This is a way to investigate a problem on
one dataset. It gives no general rule for how often to try such a move.

For a new outbreak, compare the sampled source assignments, dates and
clock across chains. Identify which changes might connect the
explanations. Keep the ordinary updates and check whether the added
moves **work in both directions**. If the choice remains unresolved,
describe the competing explanations separately and say which estimates
depend on them.
