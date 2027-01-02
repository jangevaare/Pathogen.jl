# Read counts and states over time

The probability that a person is infectious, the number of infectious
people and the maximum of that number are three different summaries of
the same histories. Choose which one you want before choosing the axes.

| Question | Makie call | What to read |
| --- | --- | --- |
| How many people are infectious? | `epidemicplot(fit)` | One distribution per time |
| How many episodes began? | `epidemicplot(fit; quantity=:incidence)` | One distribution per interval |
| Who is infectious? | `stateplot(fit; person=1, stacked=true)` | A row per person, with a breakdown of one person's possible states |
| When did the number of infectious people peak? | `epidemicplot(fit; quantity=:peak_time)` | One distribution of peak times |

The figures come from **full notebook runs**. The links lead to the code,
data and fitting instructions for each study. Each snippet uses the
variables of the linked notebook. Load a Makie backend to draw a figure.

```julia
using Pathogen
import CairoMakie
```

## How many people are infectious at the last visit?

In [Repeated infections](../examples/sis/sis.ipynb), A tests negative at
both attended visits. The middle visit was missed. B's acquisition time
is known and B stays infectious through the final visit.

```julia
answer = posterior(fit, InfectedBy(1, 2))
epidemicplot(answer; title="How many people were infectious?")
```

![Posterior probabilities of zero, one and two infectious people. At the final visit one or two people are infectious.](assets/sis-16.png)

**Read up the last column.** Since B is infectious, the probability of
two people being infectious equals the probability that A is infectious.
The notebook's independent calculation gives about 28%. The probability
of just one infectious person is therefore about 72%.

Passing `answer` selects the same draws as the source question. The count
includes histories in which A never acquired infection. Restricting the
plot to histories where A had a source would answer a different question.

Each column sums to 100%. The square-root colour scale makes small
probabilities easier to distinguish. A very light cell can still have
positive probability. For exact values, request the table.

```julia
curve = epidemic_trajectory(answer; times=[0.0, known_time, last_visit],
                            distribution=true)
curve.distribution[curve.distribution.time .== last_visit, :]
```

## Did A recover or avoid infection?

```julia
stateplot(answer; person=1, stacked=true)
```

![Probability of infectiousness for A and B. The lower panel separates A's susceptibility before infection and after recovery.](assets/sis-17.png)

Here the rows are **people**. Both people can be infectious at once,
so a column of the heat map need not sum to one. An open circle marks
a negative test, a filled circle a positive test and a small grey circle
a missed visit. A negative test can occur during an infectious episode.

In the lower panel the thickness of each band gives the probability of
one state for A. These bands add to one. A had about a 52% chance of
acquiring infection and a 28% chance of still being infectious at the
last visit. The difference, about 24%, is the probability that A had
been infected and was susceptible again.

```julia
states = state_probabilities(answer; people=1, times=[0.0, known_time, last_visit])
states[states.state .== :S, [:time, :probability, :with_episode, :without_episode]]
```

For up to twelve query times, the unstacked panel marks each probability
with a circle. Concentric circles indicate states with equal probability
at that time. Read probability from the vertical position of the centre.

Use `people=[2, 1]` to select and order rows. Choose `person` by its
original roster number. In an SEIR model, `state=:E` shows exposed
people. By default the heat map combines the infectious states. Each
cell shows the value at the nearest requested time. Use a finer grid
for short episodes. The state frequencies use saved paths and can
differ slightly from estimates that integrate over possible paths.

## What happened between inspections?

In the [greenhouse notebook](../examples/tomato/tomato.ipynb), the model
places acquisition between the last symptom-free inspection and the
first inspection that shows symptoms. How much can we learn about the days in between?

```julia
epidemicplot(fit; quantity=:incidence, times=27:82,
    title="Newly infectious plants each day",
    axis=(ylabel="Plants", xlabel="Day since 26 May", xticks=[27, 42, 56, 68, 82]))
```

![Posterior distribution of the number of new infections in each day between greenhouse inspections.](assets/tomato-incidence.png)

Each column counts new episodes in an interval that excludes its left
endpoint and includes its right endpoint. The columns on either side
of day 56 belong to different inspection periods. A change in the
distribution there can reflect the recorded totals in those periods.

## Did the outbreak ever reach 100 infectious children?

Read the [Hagelloch analysis](../examples/hagelloch/hagelloch.ipynb) for
the probability of reaching that count **on day 36**. To ask whether it
happened **at any time**, first find the maximum in each history. This
also catches peaks between grid points.

```julia
peak_height = outbreak_distribution(fit, :peak)
peak_time = outbreak_distribution(fit, :peak_time)
mass = peak_height.distribution
sum(mass.probabilities[mass.values .>= 100])
```

![Distribution of the peak number of infectious children and cumulative probability of first reaching the peak by each day in Hagelloch.](assets/hagelloch-peak.png)

The first panel answers the question by summing bars from 100 upwards.
The same calculation works for weighted draws. The second panel gives
the first time each history attained its maximum. The peak of the mean
curve can occur on a different day.

## Compose and save a figure

Use a grid position to combine panels. Back in the two-person study,
keep the returned handle to inspect the table behind the plot.

```julia
fig = CairoMakie.Figure(size=(740, 600))
panel = stateplot!(fig[1, 1], answer; person=1, stacked=true)
panel.table
CairoMakie.save("states.pdf", fig)
```

For a narrow display, select fewer people. The default categories use
the Okabe–Ito palette with grey in place of yellow on white. Disease
state heat maps use Viridis. All point markers are circles. Use the
labels and outlines as well as the colours.

See the [gallery](gallery.md) for dates, sources, rates and particle
weights. To check a particular assignment, `explore(answer)` in an
interactive Makie session links a saved history to the posterior panel.
Read frequencies from the full distribution in that panel.
