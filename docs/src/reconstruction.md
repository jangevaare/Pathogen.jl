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

The R package [outbreaker2](https://cran.r-project.org/package=outbreaker2)
supplies a [simulated outbreak](https://cran.r-project.org/web/packages/outbreaker2/refman/outbreaker2.html#fake_outbreak)
with one dated sample from each of 30 people. We know what happened in
that simulation. We can hide the answers and assess two ways of using
the same records.

1. Fit with **collection days and sequences**. R also uses the
   [generation interval distribution supplied with the data](https://www.repidemicsconsortium.org/outbreaker2/reference/fake_outbreak.html),
   the probabilities of different delays between infection in a source
   and in a recipient. Julia specifies contact rates. Both analyses
   omit the provided contact data.
2. Inspect dates, alternative parents and introductions. An **introduction**
   here is an infection with a source outside the 30-person roster.
3. Only then compare with the simulated dates and parents.

We relabelled the cases with a random permutation because their original
IDs reveal infection order. The export applies that permutation to dates,
sequences and the hidden links. It stores 55 distinct patterns across
10,000 alignment columns, preserving their frequencies. Of the 10,000
sites, 9,921 are constant across all samples. They help estimate the clock.

Pay attention to **when the sequences represent each case**. The
[original simulator](https://github.com/cran/outbreaker/blob/1.1-8/R/simOutbreak.R#L354-L388)
assigned a sequence when infection occurred. The
[collection dates](https://github.com/cran/outbreaker/blob/1.1-8/man/simulated-outbreak-dataset.Rd#L16-L24)
came later. The Julia fit treats each sequence as an observation at
collection and allows the lineage to change up to that time. This
difference can affect support for a parent and the fitted rate of change.
The exercise compares reconstructions under different assumptions.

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

| Choice | R with outbreaker2 1.1.4 | Julia with Pathogen 0.6 |
|:--|:--|:--|
| Calendar | Integer days. Each delay of 1, 2 or 3 days has probability 1/3. | Continuous time. We allow acquisition between 3.5 and 0.5 days before collection. |
| Timing of transmission | Use the generation interval supplied with the example. It weights the time between acquiring infection and passing it on. | Everyone starts susceptible on day −1. Infectiousness begins at acquisition and persists through day 14. Each infectious person contributes a rate of 1/29 per susceptible person per day. |
| Introductions | Screen for cases poorly explained by a local link. Keep the screened set fixed during the comparison. | Set outside pressure to 0.01 per susceptible person per day and estimate who was infected from outside. At least one introduction is necessary. |
| Sequence evidence | Compare sequences on each internal link. Estimate ``μ``, a probability per site per transmission in this exercise. | Score all the samples on a dated tree. Estimate ``λ`` per day. Introductions trace back to a common ancestor on day −14. |
| Missing generations | Set one generation for each internal link. | A direct link joins two people on the roster. We include no additional unobserved people. |

The Julia bounds give three equal-width day bins. On this fixed list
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

The [R model](https://pmc.ncbi.nlm.nih.gov/articles/PMC6196407/) weights
internal links using delays between infection dates. In this configuration
outbreaker2 [adds a small tail](https://github.com/cran/outbreaker2/blob/1.1.4/R/outbreaker_data.R#L114-L131)
to the supplied generation interval and normalizes the probabilities.
A long generation interval can still have support. Its [genetic score](https://github.com/cran/outbreaker2/blob/1.1.4/src/likelihoods.cpp#L95-L166)
uses pairwise differences. The two clock parameters have **different
units**. Compare questions about cases across the fits.

## Run the Julia analysis

Use the [documentation environment](examples.md) from the repository
root. The [fit script](../examples/dates-and-parents/reconstruct.jl) reads
[collection dates](../examples/dates-and-parents/sample.csv) and
[pattern counts](../examples/dates-and-parents/patterns.csv). Keep the
[licence](../examples/dates-and-parents/NOTICE.txt) with the example.

```julia
using Pathogen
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
The schedule makes individual date moves, redraws one parent, proposes
a change to a pair of dates, tries reversing a transmission and proposes
a change to a subtree with and without a time shift. A subtree consists
of one case and all its descendants. Each change must account for
the sequence evidence. The last update changes the clock.

The short default illustrates the workflow. For a comparison, inspect
[agreement between chains](diagnostics.md) for the clock, dates, sources
and total number of introductions. Use a whole retained tree for a
cluster question. Choosing each person's most likely parent separately
can give an impossible combination.

## Run the R analysis

Install `outbreaker2` 1.1.4 and `ape`. Run these commands in R from
`docs/examples/dates-and-parents`. The [input script](../examples/dates-and-parents/inputs.R)
applies the same permutation using seed 805828. Before fitting, the R
script verifies that the observation days and every alignment pattern
count agree with the files read by Julia.

```r
source("compare.R")
imports <- screen_imports()
which(imports)
draws <- compare(imports)
prop.table(table(draws$parent[draws$id == 7]))
```

The [comparison script](../examples/dates-and-parents/compare.R) screens
once with seed 40401, 5,000 screening iterations and an outlier
threshold of 5. It disables moves that can exchange an introduction
and a local case. Each of the four chains starts with a different tree
and rate. The [prior for the mutation probability](https://github.com/cran/outbreaker2/blob/1.1.4/src/priors.cpp#L39-L48)
is exponential with rate 10, restricted by the likelihood to valid
probabilities. Run 15,000 iterations, discard the first 3,000 and retain
every tenth. A parent code of zero in either result denotes an outside
introduction. A value fixed by screening will have no variation across
chains. Report it as fixed.

The screen selected cases **6, 19 and 23** in our run. Consider case 19,
sampled on day 3. The next earliest sample was on day 5. On the R
calendar, the latest possible acquisition for case 19 and the earliest
for any potential source are both day 2. An internal link requires at
least one day between infections. Case 19 must therefore be an
introduction under those rules. The continuous windows in Julia allow
two acquisitions on the same day, in a specific order.

## Open the validation file

The [validation table](../examples/dates-and-parents/validation.csv) contains
the simulated acquisition day and parent for every case. The original
variable is named `onset`. In the [original simulator](https://github.com/cran/outbreaker/blob/1.1-8/R/simOutbreak.R#L355-L398)
it is assigned when infection occurs. That use is specific to this
simulation. In a patient record, onset usually refers to symptoms.

```julia
check = DatesAndParents.check_reconstruction(draws)
using Statistics
combine(groupby(check, :introduction), nrow, :support => mean,
        :day_support => mean, :error_days => mean)
```

Read a row's `support` as the fraction of draws that assign the
simulated parent. For `day_support`, round the continuous Julia dates
to the nearest day **only for this comparison**. The column `error_days`
is the absolute difference between the mean estimated date and the
simulated acquisition day. The R analysis already has integer dates.
Its screening step fixes the introduction decisions. The corresponding
Julia probabilities are estimated from the draws. Compare local links
separately from those decisions.

With no information beyond an equally likely one-, two- or three-day
delay, predict collection day minus two. That gives a mean absolute
error of **17/30 days** here. All 30 true days lie in the allowed range
by construction. The more demanding questions are how probability is
distributed inside the range and how often a common sequence leaves
several parents plausible.

### What to change next

- Try a different screening threshold in R. Keep the screened set for
  each run alongside its results. Which links depend on a case being
  labelled an introduction?
- In Julia try `DatesAndParents.run_fit(outside=0.05)`. A larger rate
  increases the plausibility of introductions. Vary `root` separately
  to see how assumptions about ancestry affect those links.
- If you know who shared a room or a household, encode a plausible
  difference in contact rates. Assess the change in uncertainty about
  sources. A contact is a possible route. Transmission along that route
  is a separate question.
