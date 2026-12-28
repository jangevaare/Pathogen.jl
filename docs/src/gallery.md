# A figure for each question

In two of our three example histories, A acquired infection twice.
B caused one of those second episodes. That makes B the source in **one
half of the histories where A had a second episode** and **one third of
all histories**. The figure shows both denominators. When the episode
appears in every selected history, the denominators coincide and the
source probabilities appear just once.

These are **illustrative histories** in [Reading a posterior answer](@ref).
Their equal weights let us check each plotted value by hand. We keep the
three starts with `burnin=0` for this exercise. In an analysis, use retained
draws after warmup.

```@example gallery
using Pathogen, CairoMakie, Random, Distributions
CairoMakie.activate!(type="svg")
include("docs/examples/questions/answers.jl")
fit = QuestionExamples.competing_histories()
answer(q) = posterior(fit, q; burnin=0)
source = answer(InfectedBy(1, 2; episode=2, estimator=:draw))
plot(source)
```

Use `summary(source)` as the text equivalent. The weighted outcome table is
available without a graphics backend. A missing value preserves a history
in which the selected episode did not occur.

```@example gallery
source.draws[:, [:chain, :sweep, :weight, :defined, :value]]
```

## Three explanations for the same record

The first column follows A₁ → B₁ → A₂. The second shows an outside
introduction. The third has no second illness. We deliberately request
one of each. Panel counts alone cannot tell us how probable a route is.

```@example gallery
histories = realizations(MersenneTwister(43), source; n=3, strata=(true, false, :undefined))
[(h.key, h.stratum, h.basis, h.probability) for h in histories]
```

```@example gallery
plot(histories; person=1, episode=2)
```

The heatmap and individual paths below use these same illustrative histories.
A negative visit is a measurement with imperfect sensitivity. A can test
negative while infectious. Returning to susceptibility after recovery
leaves an earlier episode in the record.

```@example gallery
stateplot(source; person=1, stacked=true, examples=histories)
```

```@example gallery
source_ranking(source)
```

```@example gallery
transmissionplot(source)
```

## Presence, timing and recurrence

A acquired infection at least once in all three histories. At day 5,
A was infectious in two. Those two answers describe different parts of
the outbreak. The first counts acquisitions during follow-up. The second
uses the person's state immediately after any events on day 5.

```@example gallery
fig = Figure(size=(920,400))
posteriorplot!(fig[1,1], answer(EverInfected(1)); wrap=32)
posteriorplot!(fig[1,2], answer(InfectiousAt(1,5.)); wrap=32)
fig
```

A tested negative on day 5. The dashed line marks that observation.
Each point shows the estimate at one requested time. A
negative test can occur during an infectious episode. To show a missed
visit, pair its scheduled time with `missing`.

```@example gallery
status = [answer(InfectiousAt(1,time)) for time in 0:0.5:6]
posteriorplot(status; visits=[5.0 => false])
```

One episode has probability ⅓ and two have probability ⅔. The second
episode began on day 4 or 4.5, with equal conditional probability.
A separate mark gives the probability mass at each date.
The coloured circles identify two explicitly selected histories.

```@example gallery
date = answer(InfectionDate(1; episode=2))
examples = realizations(MersenneTwister(54), date; n=2, given=:defined)
fig = Figure(size=(940,440))
posteriorplot!(fig[1,1], answer(EpisodeCount(1)); wrap=32)
posteriorplot!(fig[1,2], date; examples, wrap=32)
fig
```

## Sequence of events and transmission links

B acquired infection before A's second episode in both histories where
the comparison is possible. The complete route A₁ → B₁ → A₂ occurred
in just one. Chronological order alone cannot establish the parent.
A tie would count against strict precedence.

```@example gallery
fig = Figure(size=(970,490))
posteriorplot!(fig[1,1], answer(Before(2,1; other_episode=2)); wrap=32)
posteriorplot!(fig[1,2], answer(TransmissionRoute(1,2,(1,2))); wrap=32)
fig
```

For a source comparison, keep the same recipient and episode. Use source
zero for outside pressure. Here the outside and B each account for half
the second episodes. A longer list can show a subset of eligible sources
without renormalizing them.

```@example gallery
outside = answer(InfectedBy(1, 0; episode=2, estimator=:draw))
posteriorplot([source, outside])
```

## How does the acquisition date change the possible sources?

Separate the second episodes by date. In the history where A acquired
infection on day 4, B was the source. In the one where A acquired it
later, the source was outside. The history without a second episode
contributes to neither column. The **All dates** column recovers the
50% estimate for B.

```@example gallery
posteriorplot([source, outside]; acquisition=date, cutpoints=[4.0])
```

Use the same recipient, episode and saved histories for the date and the
links. Each cutpoint belongs to the interval on its left. The percentages
under the headings are the probabilities of those intervals given the
episode. Read down a column to compare possible sources. A grey column
with dashes has no supported histories. The [Hagelloch
notebook](../examples/hagelloch/hagelloch.ipynb) shows how to keep the
other sources in the calculation when highlighting a few children.

## Introductions and direct children

In a separate history, two people acquired infection. Each acquisition
has an outside probability of one half. The resulting introduction
count is zero, one or two with probabilities ¼, ½ and ¼. Its mean is one.

```@example gallery
marginal = QuestionExamples.two_introductions()
count_result = posterior(marginal, IntroductionCount(); burnin=0)
@assert count_result.distribution.probabilities ≈ [0.25,0.5,0.25]
posteriorplot(count_result)
```

In the original three histories, episodes acquired by day 2 caused an
average of ⅔ direct child acquisitions each through day 6. In a separate
custom question, we count all state changes, averaging 11/3 per history.
These quantities have different units and denominators.

```@example gallery
changes = CustomQuestion("How many changes of state?",
                         draw -> length(draw.state.history);
                         outcome=:count, units="changes", always_defined=true)
fig = Figure(size=(940,480))
posteriorplot!(fig[1,1], answer(ReproductionNumber(from=0.,to=2.)); wrap=32)
posteriorplot!(fig[1,2], answer(changes); wrap=32)
fig
```

## Rates and clocks

The outside rate averages 1. The clock rate averages 0.3 substitutions
per site per time unit. The dashed curve uses the supplied clock prior on
the same scale. The logarithmic axis requires positive values.

```@example gallery
fig = Figure(size=(960,430))
posteriorplot!(fig[1,1], answer(ParameterValue(:outside)); wrap=32)
posteriorplot!(fig[1,2], answer(ClockRate()); prior=Gamma(2.,0.15),
               logscale=true, wrap=32)
fig
```

## When a date is missing or a cohort has no children

None of the selected histories has a third episode for A. In the marginal
example, conditional averaging gives a mean of 0.25 child acquisitions per
episode. Within this history the two children have independent source choices.
Only one could have a parent in the two-episode cohort. Its chance is
one half. Dividing by the two cohort members gives equal probability to
zero and 0.5 children per episode. This is a realized count per episode,
a different question from a renewal estimate of transmission over time.

```@example gallery
fig = Figure(size=(1000,410))
posteriorplot!(fig[1,1], answer(InfectionDate(1; episode=3)); wrap=32)
cohort = posterior(marginal, ReproductionNumber(); burnin=0)
posteriorplot!(fig[1,2], cohort; wrap=32)
fig
```

## Follow a fitted result into one history

Now use a separate fitted study. A has two known episodes. B is infectious
throughout. Outside exposure contributes a rate of three and B contributes
two. The conditional chance that B caused the second episode is 40%.
Counting the links in a short run can produce a different estimate.

```@example gallery
fitted = QuestionExamples.second_episode()
table = only(eachrow(posterior_estimates(fitted.fit)))
rank = only(eachrow(filter(row -> row.source == 2, source_ranking(fitted))))
matrix = only(eachrow(filter(row -> row.source == 2 && row.recipient == 1,
                             transmission_probabilities(fitted))))
@assert table.estimator == rank.estimator == matrix.estimator == fitted.estimator
@assert table.estimate ≈ rank.probability ≈ matrix.probability ≈ summary(fitted).estimate
@assert rank.episode == matrix.episode == 2
(; table.estimate, table.estimator, rank.episode, matrix.occurrence)
```

```@example gallery
chosen = realizations(MersenneTwister(902), fitted; n=3)
explore(chosen)
```

The lower probability panel summarizes the entire retained sample. In the
timeline and network above it, one possible outbreak has exactly one
parent for this episode. The recorded parent for that draw cannot tell
us the probability across all possible outbreaks. Use a connected Makie
session to browse the alternatives. The static manual shows one selection.

## Checking numerical precision

A trace uses original sweep numbers and leaves a gap at each undefined
answer. The three teaching histories contain no production sweeps, so
they cannot establish simulation precision. The precision panel reports
that limitation. For a particle analysis it displays weights with lineage
concentration. Use independent particle runs to assess simulation error.

```@example gallery
precisionplot(date)
```

Here is the corresponding precision check with actual production draws.
The estimates come from the same fit as the linked view.

```@example gallery
precisionplot(fitted)
```

To reuse a panel in a larger figure, supply a grid position or an existing
`Axis`. The returned handles expose the axis, the plotted series and the
numerical answer. To save a figure, call `save("source.svg", plot(source))`
or choose a PNG or PDF filename. No plotting call samples new histories.
