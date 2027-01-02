# Reading a posterior answer

A second episode can have three distinct explanations. Another person in the
study infected the recipient, infection came from outside, or there was no
second episode. The last possibility changes which histories can answer a
question about the source.

This example deliberately chooses three histories and gives them equal
weight. They form a small arithmetic check. They do not estimate a real
outbreak. We keep the starts with `burnin=0` here so you can count each
case by hand. In a fitted study use the saved draws after warmup.

| History | Day 1 | Day 2 | Day 3 | Later |
|:--|:--|:--|:--|:--|
| 1 | A acquires infection | A infects B | A recovers | B infects A on day 4 |
| 2 | A acquires infection | A infects B | A recovers | A stays susceptible |
| 3 | A acquires infection | A infects B | A recovers | A acquires infection from outside on day 4.5 |

## Did B infect A in the second episode?

Of the two histories with a second episode, one attributes it to B.
The answer is one half given that episode. Across all three histories,
the chance that A has a second episode and B is its source is one third.

```@example answers
using Pathogen, Random
include("docs/examples/questions/answers.jl")
fit = QuestionExamples.competing_histories()
source = InfectedBy(1, 2; episode=2, estimator=:draw)
result = posterior(fit, source; burnin=0)
answer = summary(result)
(answer.occurrence, answer.estimate, answer.joint_probability)
```

A missing answer keeps its place in the table. Replacing it by zero changes
the denominator. A zero means the episode occurred and B was not its source.

```@example answers
result.draws[:, [:chain, :sweep, :defined, :value, :weight, :conditional_weight]]
```

Each history has weight ⅓. Given the second episode, histories 1 and 3
each have weight ½. The second history keeps its row and has conditional
weight zero. The source ranking and matrix use that same episode and method.

```@example answers
ranked = source_ranking(result)
links = transmission_probabilities(result)
@assert all(links.episode .== 2)
@assert all(ranked.probability .≈ 1/2)
@assert all(ranked.joint_probability .≈ 1/3)
ranked[:, [:source, :episode, :estimator, :probability, :occurrence, :joint_probability]]
```

The outside source has index zero. The matrix groups all of B's episodes.
Use `source_probabilities(result)` to separate them. A person already
infected at entry can transmit from episode zero. A ranking of a subset,
such as `source_ranking([result])`, leaves out the other sources and keeps
the original probabilities.

### Why can two estimates differ?

Suppose the rate from A is 2 and the outside rate is 3. Given these rates
and the dates, A's share is 2/5. Six of eight recorded links might still
come from A. The conditional estimate is 40% and the recorded frequency
is 75%. A valid comparison uses 60% outside with the former or 25% with
the latter. A ranking rejects mixed methods. When sequences inform the
tree, the conditional calculation weighs each replacement parent using
the sequence likelihood, keeping all other links fixed.

An automatic question repeated after fitting keeps the plan's estimator.
A different person, time or episode is a new request. Specify
`estimator=:draw` or `estimator=:conditional` for a deliberate comparison.
If the same automatic question appears twice in a plan with different
methods, use `posterior(fit, fit.plan)` to see both in order.
Recalculate results after continuing a chain before selecting histories.

The benefit of averaging over possible links depends on the sampler and
the time taken for each calculation. Compare simulation error at equal
cost. [Liu, Wong and Kong (1994)](https://doi.org/10.1093/biomet/81.1.27)
analyze this variance comparison for data augmentation.

## Check every question against the same examples

A person can acquire infection repeatedly. Follow the **episode** through
each link. In history 1 the route A₁ → B₁ → A₂ is possible because A
recovered before the second acquisition. A person-level graph loses that
order. Each route here is evaluated jointly on one history.

| Question | Expected answer | Histories used |
|:--|--:|--:|
| Did A acquire infection? | 1 | 3 |
| Was A infectious on day 5? | 2/3 | 3 |
| How many episodes did A acquire? | 5/3 | 3 |
| When did A acquire episode 2? | Day 4.25 on average | 2 |
| Did B acquire infection before A's second episode? | 1 | 2 |
| Did B cause A's second episode? | 1/2 | 2 |
| How many introductions occurred? | 4/3 | 3 |
| Did the full route A₁ → B₁ → A₂ occur? | 1/2 | 2 |
| How many children per episode acquired by day 2? | 2/3 | 3 |
| What outside rate was supplied? | 1 on average | 3 |
| What molecular clock rate was supplied? | 0.3 on average | 3 |
| How many changes of state occurred? | 11/3 | 3 |

```@example answers
checks = QuestionExamples.questions()
questions = first.(checks)
table = posterior_estimates(fit, questions; burnin=0)
@assert table.estimate ≈ [check[2] for check in checks]
@assert table.occurrence ≈ [check[3] for check in checks]
table[:, [:question, :estimate, :used]]
```

The cohort contains A's first episode and B's first episode. They have
two direct children in history 1 and one in each of histories 2 and 3.
Average the three within-history ratios. Someone still infectious at the
end of the study could have additional children after follow-up.

## How many people were infectious?

Count the people infectious in each history before averaging. On day 5
one person is infectious in the history without a second episode and two
are infectious in each of the others. The mean of 5/3 alone hides both
possibilities. All three histories contribute, including the one in which
the source question was undefined.

```@example answers
curves = epidemic_trajectory(result; times=0:6, distribution=true)
mass = curves.distribution
day5 = mass[mass.time .== 5, :]
@assert day5.count == [1, 2]
@assert day5.probability ≈ [1/3, 2/3]
day5
```

Each time has its own probability distribution. To count new episodes
instead, set `quantity=:incidence`. The times then specify the edges of
intervals that include the right endpoint.

```@example answers
states = state_probabilities(result; people=1, times=[0., 3., 5.])
states[:, [:time, :state, :probability, :with_episode]]
```

State probabilities count saved paths. The `with_episode` column tells
how often someone was in that state and had already experienced infection
during the study, including infection at entry. A is susceptible at entry
and again on day 3. Only the latter follows recovery. For a peak date use
`outbreak_distribution(result, :peak_time)`, which finds a peak within each
history. The peak of the average curve can be on a different day.

To inspect the links, dates and parameters from the same saved history,
`realizations` keeps them together. If a model has no stored network but
allows compatible links to be drawn, `example.provenance` identifies this
augmentation. A sample chosen to illustrate distinct outcomes need not
reflect their posterior frequencies.

## Distinguish the spread of the outbreak from the error of an estimate

Consider two acquisitions. Each has a one-half probability of coming
from outside given this history. The conditional mean is one. The chance
of exactly one introduction is only one half.

```@example answers
marginal = QuestionExamples.two_introductions()
introductions = posterior(marginal, IntroductionCount(); burnin=0)
introductions.distribution
```

The probabilities at zero, one and two introductions are ¼, ½ and ¼.
Averaging over an unknown source can improve precision. A distribution
of these averages can hide uncertainty about how many introductions
actually occurred. A result with `resolution=:mean_only` supports a mean
alone. For dates and counts with full distribution support, read `lower`,
`median`, `upper` and `level` as a conditional equal-tail interval and median.

In this example B and C acquired infection during follow-up. B may have
infected C. A was infected at entry, so A is outside this acquisition
cohort. With probability ½ the cohort produced zero children, and with
probability ½ it produced one. Dividing by two episodes gives equal mass
at 0 and 0.5 children per episode and a mean of 0.25.

```@example answers
offspring = posterior(marginal, ReproductionNumber(); burnin=0)
@assert offspring.distribution.probabilities ≈ [0.5, 0.5]
offspring.distribution
```

For independent origins within a history, combine one yes/no probability
per child using the [Poisson-binomial distribution](https://www3.stat.sinica.edu.tw/statistica/j7n4/j7n44/j7n44.htm).
Divide each possible count by that history's cohort size before mixing
over histories. Empty cohorts contribute to the probability of absence
and have no ratio. Sequence evidence can make the links dependent. In
that case use the jointly recorded links. Renewal estimates from
incidence answer [a different question](reproduction.md).

For an MCMC analysis, `mcse` estimates the simulation error of the mean.
It uses non-overlapping batches on each chain's original saved time scale,
with a check against variation between chains. Undefined dates contribute
zero to the centred ratio calculation. Their absence still affects the
occurrence estimate and its own `occurrence_mcse`. `effective_samples` uses
the variance of that same series. `rhat` compares split chains on its
original scale. A missing diagnostic can reflect short runs, sparse events
or a flat trace. Read `diagnostic` and inspect the individual chains.
An error estimate based on eight batches per chain can itself be noisy,
even after a long run. For a more dependable check, compare independent
runs and increase both the size and the number of batches.
See [Flegal and Jones (2010)](https://doi.org/10.1214/09-AOS735) on
batch means and [Vehtari et al. (2021)](https://doi.org/10.1214/20-BA1221)
on the limitations of conventional split-chain diagnostics.

A tempered analysis uses only cold chains. For weighted particles,
`effective_particles` and `effective_lineages` measure concentration within
the event. Repeat the full particle analysis independently to assess
simulation error. A finite `log_occurrence` can preserve evidence even
when `occurrence` is too small to represent on the ordinary scale.
For a yes or no question, `log_joint_probability` gives the log probability
that the event occurred and the answer was yes. A finite value can
distinguish a very unlikely source from an impossible one, even when
`joint_probability` rounds to zero.

## Repeat the measurement or repeat the outbreak

```@example answers
checks = posterior_predictive(MersenneTwister(55), result;
                              n=3, outbreak=:same)
[check.observations.data for check in checks]
```

Here the epidemic histories stay fixed while the tests are repeated.
Choose `outbreak=:new` to draw new paths from the same entry states and
posterior parameters, then generate measurements for those paths. The
original fixed paths and recorded tests do not constrain a new outbreak.
