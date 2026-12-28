# Choose what to show

Choose a question before selecting a plot. A date, an illness count
and a possible source have different denominators.

| Question | Makie call | What to read |
| --- | --- | --- |
| When did acquisition occur? | `posteriorplot(date)` | Cumulative probability given the episode, alongside its probability of occurring |
| How many people were infectious? | `epidemicplot(fit)` | All supported counts at each time |
| Who was infectious? | `stateplot(fit; person=1, stacked=true)` | State probabilities for each time and person |
| Who could have infected a case? | `posteriorplot(sources; acquisition=date, cutpoints)` | Source shares conditional on the date and averaged over dates |
| Which parameter values fit together? | `posteriorplot(scale, exponent)` | The posterior weight of paired draws in each cell |

The examples below use three deliberately chosen starting
states at sweep zero. We include them with `burnin=0` to check the arithmetic
by hand. In a fitted study use the draws retained after warmup.

```@example linked
using Pathogen, CairoMakie
CairoMakie.activate!(type="svg")
include("docs/examples/questions/answers.jl")
fit = QuestionExamples.competing_histories()
result = posterior(fit, InfectedBy(1, 2; episode=2, estimator=:draw); burnin=0)
plot(result)
```

A has a second episode in two of the three histories. In one B is the
source, so B accounts for half of second episodes and one third of all
histories. [Read the numerical answer](posterior.md) for the same calculation.

## Read the count distribution at each time

How many people were infectious on day 5? B was infectious in every
history. A was infectious in two of the three. The probability of one
infectious person is therefore ⅓, and the probability of two is ⅔.
The mean of 5/3 is between those outcomes.

```@example linked
epidemicplot(result; times=0:6)
```

Each column sums to 100%. Zero is white and larger probabilities are
darker on a scale shared across columns. Very small probabilities can
look white too. The square-root colour scale helps distinguish low probabilities.
Read the percentages from the colour bar. For the exact numbers, use
the table behind the figure.

```@example linked
curve = epidemic_trajectory(result; times=0:6, distribution=true)
curve.distribution[curve.distribution.time .== 5, :]
```

Prevalence counts people at the requested times, after any changes at
those times. Set `quantity=:incidence` to count **new episodes** in each
interval. Each interval excludes its left endpoint and includes its right
endpoint. A can contribute to that total twice.

```@example linked
epidemicplot(result; quantity=:incidence, times=0:6)
```

The most likely count in each column can come from different histories.
For a question about the course of an entire outbreak, compute the answer
within each history first. For example, `epidemicplot(result; quantity=:peak_time)`
summarizes the first time each history reaches its own peak. A peak in
the mean curve can occur on a different day.

## Read the state of each person

The heatmap shows the probability of being infectious on a fixed scale
from zero to one. A filled circle marks a positive test, an open circle a negative
test and a smaller grey circle a missed visit.
On day 5, A's test was negative even though two histories have A infectious
then. Imperfect tests allow that combination.

```@example linked
stateplot(result; person=1, stacked=true, times=0:0.1:6)
```

A starts susceptible (S), becomes infectious (I) and returns to S. In the
lower panel the thickness of each band gives a probability. The bands add
to one at each time. They separate susceptibility before the first infection
from susceptibility after recovery. Compare the probability of being in
S with the probability of being in S after an episode.

```@example linked
states = state_probabilities(result; people=1, times=[0., 3., 5.])
states[states.state .== :S, [:time, :probability, :with_episode, :without_episode]]
```

Use `people=[2,1]` to select and order roster rows. In a larger study,
choose a manageable subset and supply `person` as the original roster
number. In an SEIR model, `state=:E` shows exposure before infectiousness.
Leaving `state` unset combines only the infectious states. Each
[heatmap cell](https://docs.makie.org/stable/reference/plots/heatmap)
shows the value at the nearest query time. Use a finer grid when an
episode may be short. With a few query times, the individual panel uses
points or stacked bars. These frequencies always use saved paths and
can differ from an estimate that averages over other possible paths.

## Read two parameters together

The [Hagelloch analysis](../examples/hagelloch/hagelloch.ipynb) estimates
a rate at one metre and an exponent controlling how fast the rate falls
with distance. The nearest distinct homes were about 7.9 metres apart.
Different combinations can produce similar rates at observed distances.

![Joint distribution of the spatial scale and distance exponent in the Hagelloch fit. Higher scales occur with larger exponents.](assets/hagelloch-joint.png)

```julia
scale = posterior(fit, ParameterValue(:scale))
exponent = posterior(fit, ParameterValue(:exponent))
posteriorplot(scale, exponent; bins=40)
```

Here **the whole grid sums to 100%**. Each cell receives the weights of
draws in which both parameters fall in its ranges. Changing the number of
bins changes the area of a cell and therefore its probability. Both answers
must use the same fit and saved draws.

## Compose and save a figure

To compose a figure, call `stateplot!(fig[1,1], result; person=1)` in a
free grid position. Its `table` field contains the plotted probabilities.
Keep that table and the identities of the selected histories with your
figure. Use `save("outbreak.pdf", fig)` for print or a PNG file for a
notebook.

## Read the marks

The default categories use the Okabe–Ito palette with grey in place of
yellow on white. Probability heatmaps for disease states use Viridis.
All point markers are circles. Follow the outlines and labels as well
as the colours. For example, the disease process starts each transition
at an open circle and ends it at a filled circle.

## Read on a small screen

Filter the roster to the people the reader needs to compare. For a
dark background, increase the contrast of the labels. This example
keeps the selected person's state probabilities below the roster.

```julia
with_theme(theme_dark(); textcolor=:gray90) do
    stateplot(result; people=[1, 2], person=1, stacked=true, size=(420, 680))
end
```

## Inspect a saved history

For a specific question about compatibility, such as whether an assigned
parent was infectious at the time of acquisition, `explore(result)` lets
you inspect a saved history in a connected Makie session. The timeline,
network and genealogy update together. The posterior panel still uses
the full selection. Read frequencies from that panel.
