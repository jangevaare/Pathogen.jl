# When several cases have identical sequences

Two people, A and B, have matching sequences. A was sampled first.
Could a third person, G, have infected both of them?

**Source support** is the probability of a particular source given the
records and the model. It depends on who could have transmitted when,
on the other plausible sources and on how much genetic change we expect
over time.

## First, work through two possibilities

G was infectious before follow-up and infected A on day 6.5. Either
G or A infected B. Both potential sources remain infectious. We have
a sample from A on day 9 and from B on day 10. We have no sequence
from G.

```@raw html
<div class="pg-lab" data-activity="ancestry"></div>
```

This model follows one lineage per infection episode. Each transmission
splits a lineage in two. Trace the branches back from the two samples.
Suppose B acquired on day 8. If A infected B, the lineages separate on
day 8. The sample from A
has one day of independent change and B has two, giving **three days**
of branch time. If G infected both, the lineages separated on day 6.5.
The branches add up to **six days**. Over a longer time we expect
more differences on average.

Assume the two sources contributed equally to B's infection risk. Use
a simple clock with ``λ=0.0001`` per day. With matching sequences the
probability that A infected B is about **90%**. With six differences
at the same dates the probability drops to **13%**. Change the clock,
dates or risk contributions before transferring this reasoning to your
study.

```@example twosources
include("docs/examples/dates-and-parents/two_sources.jl")
[TwoSources.compare(; day=d, differences=k)
 for d in (8.0,9.0,9.5) for k in (0,6)]
```

The [Julia script](../examples/dates-and-parents/two_sources.jl) checks
each result against the complete epidemic and genetic scores. Why do
the last two dates give the same probability? If A transmits **after**
A's sample was taken, trace B's ancestry back through the time of
transmission to that earlier sample. The path between samples then
spans one day in either case. The probability of the dates themselves
can still differ. We are comparing sources **at fixed dates**.

### Check the calculation

With the [JC69 clock](genetics.md), a site has four possible bases.
From any one base it can change to any of the other three, each at rate
``λ/4``. Given one observed base and a total distance ``d`` in days on
the tree, the probability of the same base in the other sample is
``s(d)=(1+3\exp(-λd))/4``. For one particular different base the
probability is ``c(d)=(1-\exp(-λd))/4``. With ``k`` differences at
10,000 independent sites the likelihood, up to common factors, is

```math
L(d)=s(d)^{10000-k}\ c(d)^k.
```

Let ``q`` be A's contribution divided by the total rate of B's acquisition.
For direct and shared-source distances ``d_A`` and ``d_G``, the
probability of direct transmission becomes

```math
\frac{q L(d_A)}{q L(d_A) + (1-q) L(d_G)}.
```

The other epidemic terms cancel because the dates are the same and
nothing else depends on which transmission occurred. With more samples,
a source change can affect several branches. Use the likelihood of the
[whole genealogy](genetics.md) then. A score based on just the closest
pair can miss those changes.

## A reconstruction with 30 simulated cases

The [simulated outbreak](datasets.md#Simulated-dates-and-parents)
has one dated sample from each of 30 people. We know what happened
in the simulation, so we can hide the answers and assess the fit.

1. Fit with **collection days and sequences**. Leave the contact data
   and the simulated generation interval distribution out of the fit.
2. Inspect dates, alternative parents and introductions. An **introduction**
   here is an infection with a source outside the 30-person roster.
3. Only then compare with the simulated dates and parents.

We relabelled the cases with a random permutation because their original
IDs reveal infection order. The supplied tables use the same permutation
for dates, sequences and hidden links. They store 55 distinct patterns across
10,000 alignment columns, preserving their frequencies. Of the 10,000
sites, 9,921 are constant across all samples. They help estimate the clock.

Pay attention to **when the sequences represent each case**. The
[original simulator](https://github.com/cran/outbreaker/blob/1.1-8/R/simOutbreak.R#L354-L388)
assigned a sequence when infection occurred. The
[collection dates](https://github.com/cran/outbreaker/blob/1.1-8/man/simulated-outbreak-dataset.Rd#L16-L24)
came later. The Julia fit treats each sequence as an observation at
collection and allows the lineage to change up to that time. This
difference can affect support for a parent and the fitted rate of change.

```@example parents
include("docs/examples/dates-and-parents/reconstruct.jl")
samples = DatesAndParents.observed()
group = filter(s -> s.sequence == samples[7].sequence, samples)
sort([(s.time,s.individual) for s in group])
```

Cases 18, 10, 7 and 20, in collection order, have identical sequences.
Case 7 was sampled on day 10. If collection can follow infection by
one, two or three days, its possible infection days are 9, 8 and 7.
Case 10 was sampled on day 9. Their infection windows overlap. An
earlier collection does not guarantee an earlier infection.

## Make the assumptions explicit

| Choice | Assumption |
|:--|:--|
| Calendar | We allow acquisition between 3.5 and 0.5 days before collection. |
| Transmission | Everyone starts susceptible on day −1. Infectiousness begins at acquisition and persists through day 14. Each infectious person contributes a rate of 1/29 per susceptible person per day. |
| Introductions | Set outside pressure to 0.01 per susceptible person per day and estimate who was infected from outside. At least one introduction is necessary. |
| Sequence evidence | Score all samples on a dated tree. Estimate ``λ`` per day. Introductions trace back to a common ancestor on day −14. |
| Missing generations | A direct link joins two people on the roster. We include no additional unobserved people. |

The acquisition bounds give three equal-width day bins. On this fixed list
of cases with constant delay density and all samples observed, the delay
density factor would be constant across allowed dates. This shortcut
may fail if the delay varies within those bounds, only some illnesses
are detected or follow-up truncates the delay. See [reports](surveillance.md).

The [Julia model](../examples/dates-and-parents/reconstruct.jl) includes
each person's time spent susceptible in this roster. It makes strong
assumptions about ongoing infectiousness and the origin of introductions.
The common root says the introductions are related. The choice of day
−14 is illustrative. The analysis cannot estimate community incidence
from the case list.

## Fit the model

Use the [documentation environment](examples.md) from the repository
root. The [fit script](../examples/dates-and-parents/reconstruct.jl) reads
[collection dates](../examples/dates-and-parents/sample.csv) and
[pattern counts](../examples/dates-and-parents/patterns.csv). Keep the
[licence](../examples/dates-and-parents/NOTICE.txt) with the example.

```julia
using Pathogen, DataFrames, Statistics
include("docs/examples/dates-and-parents/reconstruct.jl")
fit = DatesAndParents.run_fit()
display(move_diagnostics(fit))
draws = DatesAndParents.records(fit)
q = DatesAndParents.case_summary(draws, 7)
q.delay
first(q.origins, 5)
```

The fit uses four different starting trees, dates and clock rates.
The clock has a Gamma prior with shape 2 and mean 0.0001 per day.
The pilot chooses a schedule. Inspect `move_diagnostics(fit)` to see
which updates ran and how often they changed the history. Each change
must account for the sequence evidence. An outside introduction is
recorded as parent zero.

The short default illustrates the workflow. For a comparison, inspect
[agreement between chains](diagnostics.md) for the clock, dates, sources
and total number of introductions. Use a whole retained tree for a
cluster question. Choosing each person's most likely parent separately
can give an impossible combination.

### What if only some specimens have usable sequences?

Keep all 30 acquisition windows and allow everyone to transmit. For
example, suppose only the specimens from cases 1 through 10 yielded
usable sequences. Continue in the same Julia session.

```julia
partial = DatesAndParents.run_fit(sequenced=1:10)
records = DatesAndParents.records(partial)
DatesAndParents.case_summary(records, 19)
```

Case 19 can still be a source. Compare its proposed parents and dates
across chains as well as between fits. Changing which people have
sequences changes the evidence, even at the same percentage sequenced.

This comparison assumes the absence of a sequence carries no further
information about the history once we know the recorded observations.
For example, if success depends on unobserved time since infection,
the probability of a usable sequence may need its own
[observation model](surveillance.md).

With just **one sequence** and the stationary JC69 model, every base
has probability one quarter on its own. The genetic likelihood then
has the same value for every permitted history and clock rate. You can
check that fit against the [exact distribution of introductions](tempering.md#An-exact-count-at-weight-zero).

## Open the validation file

The [validation table](../examples/dates-and-parents/validation.csv) contains
the simulated acquisition day and parent for every case. The original
variable is named `onset`. In the [original simulator](https://github.com/cran/outbreaker/blob/1.1-8/R/simOutbreak.R#L355-L398)
it is assigned when infection occurs. That use is specific to this
simulation. In a patient record, onset usually refers to symptoms.

```julia
check = DatesAndParents.check_reconstruction(draws)
combine(groupby(check, :introduction), nrow, :support => mean,
        :day_support => mean, :error_days => mean)
(mean(check.day_support), mean(check.error_days))
```

Read a row's `support` as the fraction of draws that assign the
simulated parent. For `day_support`, round the continuous Julia dates
to the nearest day **only for this comparison**. The column `error_days`
is the absolute difference between the mean estimated date and the
simulated acquisition day. Compare local links separately from
introductions because they ask different questions.

With no information beyond an equally likely one-, two- or three-day
delay, predict collection day minus two. That gives a mean absolute
error of **17/30 days** here. All 30 true days lie in the allowed range
by construction. The more demanding questions are how probability is
distributed inside the range and how often a common sequence leaves
several parents plausible.

## What did the reconstruction recover?

For a more demanding check, extend the run and recompute the summaries
above on the new draws.

```julia
fit = DatesAndParents.run_fit(seed=484, warmup=20_000, sweeps=100_000, every=20)
draws = DatesAndParents.records(fit)
check = DatesAndParents.check_reconstruction(draws)
```

One longer run gave the following estimates. The pilot can select
different updates on another run.

| Question for these records | Estimate |
|:--|--:|
| Probability assigned to the true parent, averaged over 27 local cases | 53.1% |
| Probability of an outside source, averaged over three actual introductions | 98.3% |
| Probability assigned to the actual infection day, averaged over 30 cases | 37.9% |
| Average absolute difference between an estimated mean date and the actual date | 0.65 days |

The first row measures how much probability the fit placed on the
true parent. To measure how often choosing the most likely parent
would give the right answer, count how often that parent was correct.
The last row is worth comparing with the simple prediction of
collection day minus two. That had an error of 0.57 days here.

### How much did fixing the introductions matter?

Select trees with **exactly** the simulated introductions, cases 6,
19 and 23. Each tree has one row per case. We keep all 30 rows together
or discard them together. Filtering individual rows could mix assignments
from incompatible trees.

```julia
include("docs/examples/dates-and-parents/link_check.jl")
result = LinkCheck.compare(draws; screened=[6,19,23])
result.matched_per_chain
(result.support, result.matched, result.change_mcse)
```

In this run **19,004 of 20,000** trees matched. Among those
trees the mean probability assigned to the true local parent was
53.23%, up from 53.08%. The change was **0.15 percentage points**,
with a Monte Carlo standard error of about 0.023 points. Conditioning
on the correct introductions made little difference for these local links.

The [calculation](../examples/dates-and-parents/link_check.jl) also
gives diagnostics for the mean over local cases using all trees. To
estimate the error in the change, we use the same draws for both answers.
If very few trees match, this comparison can be unreliable.
Check the count in each chain.

### Identical sequences can leave several parents plausible

Case 10 infected case 7. The fit gave case 18 about 34% probability
and case 10 about 29%. For these probabilities the estimated
[Monte Carlo standard errors](diagnostics.md) were about half a
percentage point each. All three sequences were identical.
Longer runs can narrow the error in a calculated probability.
They cannot supply information missing from a study.

!!! note "Precision of the average over local cases"
    We retained 5,000 trees per chain across four chains.
    For the average probability assigned to the true local parent,
    [R̂](diagnostics.md) was 1.0003. This statistic compares variation
    across and within chains. The bulk effective sample size was about
    6,060, an estimate of how many independent draws would give similar
    information. The Monte Carlo error was about 0.13 percentage points.
    Individual dates still need their own checks.

## Does the assumed common ancestor matter?

In the main Julia run, we started with one, five, three and one
introductions. Every saved tree after warmup had three introductions.
Some cases changed between a local and an outside source, even though
the count stayed the same. A constant count leaves R̂ undefined.

We checked how readily the sampler could leave three introductions.
In 100 saved trees per chain we considered replacing the parent of
one randomly chosen case given the dates, clock, sequences and all
other links. The chance of changing the count was below one in a
million in every tree. This check describes one update. It cannot
tell us how much probability lies in other parts of the posterior.

We then changed one assumption at a time. Each comparison used
15,000 warmup and 60,000 production sweeps per chain, retaining every
fifteenth sweep.

- **More pressure from outside.** With `outside=0.05` and `seed=715`
  we again saw three introductions in every saved tree. Average
  support for the true local parent was 53.0%, close to 53.1%.
- **A more recent common ancestor.** With `root=-4.0` and `seed=1607`
  two chains retained one introduction throughout and two retained
  three. The first pair estimated a faster clock. R̂ was 1.57 for
  the clock and 2.83 for the average probability of outside infection
  among the three true introductions. The average over the 27 local
  cases had a less worrying R̂ of 1.008. That could hide the problem.
  The numbers of trees matching the simulated introductions were
  0, 3,922, 3,908 and 0 in chains 1 to 4. Half the chains never contributed to the
  conditional comparison. We would withhold pooled estimates here.

You can see the problem even without a validation file. In Julia,
look at the counts and the clock in each chain. Reuse `draws` from
one fit above.

```julia
by_tree = combine(groupby(draws, [:chain, :sweep]),
                  :parent => (x -> count(iszero, x)) => :introductions,
                  :clock => first => :clock)
combine(groupby(by_tree, :chain),
        :introductions => extrema => :observed_range,
        :clock => mean => :average_clock)
```

### What to change next

The next chapter [changes two sources and the clock together](introductions.md).
It asks whether this proposal lets the chains leave their starting
explanation. Other useful checks look at the modelling assumptions.

- Try `DatesAndParents.run_fit(outside=0.05)`. A larger rate
  increases the plausibility of introductions. Vary `root` separately
  to see how assumptions about ancestry affect those links.
- If you know who shared a room or a household, encode a plausible
  difference in contact rates. Assess the change in uncertainty about
  sources. A contact is a possible route. Transmission along that route
  is a separate question.
