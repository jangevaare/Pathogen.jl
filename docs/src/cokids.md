# How many other people became infected at home?

Imagine two households. In one, a child brought the infection home. In the
other, an adult did. In each, three more people could become infected.
How often would we expect no more cases? How often would all three become
infected?

The **final size** is the number of people infected by the end of an
outbreak, including the people who introduced it. Here we count the
additional cases so that zero has a simple meaning. A **primary case**
is someone the study classified as introducing infection into the
household. A **secondary case** in this table is anyone else who became
infected. They could have acquired infection from another secondary case.

## Start with the households you can compare

The Dutch [CoKids study](https://doi.org/10.1371/journal.pcbi.1011832)
recorded 59 household outbreaks in the final-size table. Of the 22
households with two children and two adults, 18 had exactly one primary
case. The [eight counts](../examples/cokids/households.csv) below reproduce
the observed points in [Figure 4](https://doi.org/10.1371/journal.pcbi.1011832.g004).

| Primary case | No more cases | One | Two | Three | Any more cases |
|:--|--:|--:|--:|--:|--:|
| Child | 2 | 1 | 0 | 1 | 2 of 4 |
| Adult | 9 | 2 | 0 | 3 | 5 of 14 |

The outcome is whether a **household** with one classified primary had
any further cases recorded. In the child row, one child and two adults
remain at risk. In the adult row, two children and one adult remain.
These groups differ both in the primary case's age and in who was exposed.

With so few households the uncertainty is substantial. Treat each
household as an independent trial with a common chance of at least one
additional case within each row. The exact 95% binomial confidence
interval is 7–93% for the first row and 13–65% for the second.
The interval method covers the true probability at least 95% of the time
in repeated samples under those assumptions. The observed proportions
alone offer little precision for an age comparison.

!!! note "Which denominator?"
    The article text near Figure 4 mentions 18 adult introductions. The
    released rows and plotted proportions give 14 in that group and 18
    overall. The [data notes](datasets.md) explain the selection.

## Vary the duration of infectiousness

Choose the age group of the primary case. Move the slider from one
infectious stage to 50. Compare the probability of no more cases.
All stages allow transmission at the same rates. Only the spread of
the infectious durations changes. Each interval in the chart applies
to one count category considered separately.

```@raw html
<div class="pg-lab" data-activity="household"></div>
```

One unit of time is one **mean infectious period**. A single stage
has an exponential waiting time. Some people recover almost immediately.
With `k` stages, each at rate `k`, the time to recovery is the sum of
`k` independent waiting times. This is a Gamma distribution with shape
`k`, mean one and standard deviation ``1/\sqrt{k}``. With 50 stages,
people remain infectious for more similar lengths of time.

Consider a child who is the primary case. Use these illustrative rates
per infectious period for each possible recipient, from the rounded
estimates in [Table 3](https://doi.org/10.1371/journal.pcbi.1011832.t003).

| Source | To one child | To one adult |
|:--|--:|--:|
| Child | 0.97 | 0.13 × 2.4 = 0.312 |
| Adult | 0.13 | 0.13 |

The child's total outward rate at the start is 1.594. If infectious
for exactly one unit, the chance of no infectious contact is
``\exp(-1.594)``. Averaging over the possible durations gives
``(1+1.594/k)^{-k}``. Moving from one to 50 stages lowers the chance
of no further cases from 38.6% to 20.8%. Long infectious periods cannot
compensate for every short one because the probability of at least one
contact can never exceed one.

The rates use single values to isolate this comparison. The product of
two reported medians need not be the median of their product. The
researchers used these same households to estimate the rates. Agreement
here is an in-sample check. To test how well the model predicts in new
households, we would need data set aside before fitting.

The published model carried uncertainty in the rates into its predictions.
Its prediction intervals answer a different question from the confidence
intervals on the observations.

## Simulate one possible transmission network

```@example cokids
using Pathogen, StableRNGs
include("docs/examples/cokids/households.jl")
m = CoKids.model("child"; stages=50)
sim = CoKids.household(StableRNG(901), m)
length(collect(acquisitions(sim.history)))
```

An entry infection supplies the primary case. The model allows no
further introductions. Each susceptible household member is exposed to
everyone currently infectious. Each newly infected person starts in
stage one and eventually leaves the infectious stages. The example
checks that no one is still infectious at the end of follow-up. Only
acquisitions during follow-up appear in the count above.

```@example cokids
CoKids.table("adult"; stages=50)
```

The last column gives probabilities from the model. The calculation
below checks them without simulation. In a four-person household this
also gives a way to fit a final-size model without sampling unobserved
dates. There are only eight possible sets of infected people once we fix
the primary case.

## Check all eight possible sets

Suppose that each person would make contacts at a constant rate with
each other member while infectious. A contact transmits if the recipient
is still susceptible. Conditional on that person's duration, the contact
processes are independent. Unconditionally they are related because one
long infectious period allows more contacts with **every** recipient.

For a set of people ``B`` containing the primary case, write ``e_j(B)``
for the probability that person ``j`` would make no contact outside
``B`` during their infectious period. Add the rates ``w_{ji}`` first,
then average over the one duration shared by those contacts.

```math
e_j(B) = \left(1+\frac{\sum_{i\notin B}w_{ji}}{k}\right)^{-k}.
```

Imagine drawing those possible contacts in advance, even for people who
may never become infected. If nobody in ``B`` would contact anyone
outside it, the final infected set ``A`` must lie inside ``B``.
The people in ``B`` who escape infection never use their contacts.
Their unused contacts are independent of the event that the final
infected set is ``A``. Writing ``p(A)`` for that event's probability gives

```math
\prod_{j\in B}e_j(B)
=\sum_{A\subseteq B} p(A)\prod_{j\in B\setminus A}e_j(B).
```

The term for ``A=B`` is just ``p(B)``. Start with the primary case alone
and work upwards in set size. Subtract the terms for smaller sets already
computed. Finally add the probabilities for all sets of the same size.

```@example cokids
p = CoKids.expected("child")
@assert sum(p) ≈ 1
@assert p[1] ≈ (1 + 1.594/50)^(-50)
round.(p; digits=4)
```

In a larger household, each extra susceptible doubles the number of
candidate sets. Grouping people with identical risks can reduce the
work. The authors' [R and Stan analysis](https://github.com/mvboven/sars2-households/tree/v1.0/scripts)
uses age groups and includes the risk of introduction. The
[Julia example](../examples/cokids/households.jl) lets you change the
disease stages or give two people in the same age group different
contact rates. It holds the introduction fixed.

Final counts cannot identify the length of a day on this model's clock.
Multiplying all rates by the same number speeds up the process without
changing those counts. For questions about timing, start with data such
as [repeat visits](panels.md) or [dated samples](reconstruction.md).
