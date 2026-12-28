# A figure for each question

In two of our three example histories, A acquired infection twice.
B caused one of those second episodes. That makes B the source in **one
half of the histories where A had a second episode** and **one third of
all histories**. The figure shows both denominators.

These are the deliberately selected histories in [Reading a posterior answer](@ref).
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
The curve joins estimated probabilities at the requested times. A
negative test can occur during an infectious episode. To show a missed
visit, pair its scheduled time with `missing`.

```@example gallery
status = [answer(InfectiousAt(1,time)) for time in 0:0.5:6]
posteriorplot(status; visits=[5.0 => false])
```

One episode has probability ⅓ and two have probability ⅔. The second
episode began on day 4 or 4.5, with equal conditional probability.
A vertical jump in the cumulative curve marks the full mass at a date.
The triangles identify two explicitly selected histories.

```@example gallery
date = answer(InfectionDate(1; episode=2))
examples = realizations(MersenneTwister(54), fit, date; n=2, given=:defined)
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
                         outcome=:count, units="changes")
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

## When the answer is missing or only a mean is available

None of the selected histories has a third episode for A. In the marginal
example, conditional averaging gives a mean of 0.25 child acquisitions per
episode. The latter calculation does not identify the spread of realized
offspring counts. These panels make the two limitations visible.

```@example gallery
fig = Figure(size=(1000,410))
posteriorplot!(fig[1,1], answer(InfectionDate(1; episode=3)); wrap=32)
cohort = posterior(marginal, ReproductionNumber(); burnin=0)
posteriorplot!(fig[1,2], cohort; wrap=32)
fig
```

## Checking numerical precision

A trace uses original sweep numbers and leaves a gap at each undefined
answer. The three teaching histories contain no production sweeps, so
they cannot establish simulation precision. The precision panel reports
that limitation. For a particle analysis it displays weights with lineage
concentration. Use independent particle runs to assess simulation error.

```@example gallery
precisionplot(date)
```

To reuse a panel in a larger figure, supply a grid position or an existing
`Axis`. The returned handles expose the axis, the plotted series and the
numerical answer. To save a figure, call `save("source.svg", plot(source))`
or choose a PNG or PDF filename. No plotting call samples new histories.
