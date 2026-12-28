# Choose what to show

Did B cause A's second infection? Start with `plot(result)` for the
probabilities, `plot(examples)` for whole outbreaks that could explain
the observations and `explore(result)` to follow one outbreak across views.

These **illustrative histories** are three deliberately chosen starting
states at sweep zero. We include them with `burnin=0` to check the arithmetic
by hand. In a fitted study use the draws retained after warmup.

```@example linked
using Pathogen, CairoMakie, Random
CairoMakie.activate!(type="svg")
include("docs/examples/questions/answers.jl")
fit = QuestionExamples.competing_histories()
result = posterior(fit, InfectedBy(1, 2; episode=2, estimator=:draw); burnin=0)
plot(result)
```

A has a second episode in two of the three histories. In one B is the
source, so B accounts for half of second episodes and one third of all
histories. [Read the numerical answer](posterior.md) for the same calculation.

## Compare three explanations

Choose one example for each outcome. Each column keeps its original dates
and links. The number of columns per outcome is our choice. Estimate the
frequency of each outcome from the full sample.

```@example linked
examples = realizations(MersenneTwister(61), result; n=3, strata=(true, false, :undefined))
plot(examples)
```

- **B is the source.** A infects B on day 2. A recovers on day 3 and
  acquires infection from B on day 4. The route is A₁ → B₁ → A₂.
- **Outside is the source.** A's second episode starts on day 4.5.
- **No second episode.** A stays susceptible after recovery.

Seeing individual outcomes alongside a probability summary helps show
which events can occur together. [Hullman, Resnick and Adar (2015)](https://doi.org/10.1371/journal.pone.0142444)
studied this idea with animated draws. Here the three alternatives stay
side by side so you can trace each arrow.

## Read the state of each person

The heatmap shows the probability of being infectious on a fixed scale
from zero to one. A filled circle marks a positive test, an open circle a negative
test and a smaller grey circle a missed visit.
On day 5, A's test was negative even though two histories have A infectious
then. Imperfect tests allow that combination.

```@example linked
stateplot(result; person=1, examples, stacked=true, times=0:0.1:6)
```

A starts susceptible (S), becomes infectious (I) and returns to S. In the
middle panel the thickness of each band gives a probability. The bands add
to one at each time. They separate susceptibility before the first infection
from susceptibility after recovery. The rows below give A's actual changes
in each example. Numbered circles mark acquisitions. Compare the probability
of being in S with the probability of being in S after an episode.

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

## Compare the record with a possible history

```@example linked
fig = Figure(size=(1060, 790))
Label(fig[0,1:2], "Illustrative histories", font=:bold)
processplot!(fig[1,1], fit.model)
evidence = evidenceplot!(fig[1,2], fit; example=first(examples))
Legend(fig[2,1:2], evidence; orientation=:horizontal, framevisible=false, unique=true)
epidemicplot!(fig[3,1], result; examples)
epidemicplot!(fig[3,2], result; quantity=:peak_time)
fig
```

The top row shows allowed transitions and observed records alongside one
possible history. The lower left panel shows prevalence, the number of
infectious people. The blue mean and pointwise interval summarize all
selected histories at each grid time. An interval's upper edge can come
from different histories at different times. The orange
[steps](https://docs.makie.org/stable/reference/plots/stairs) change at
the actual event times of each example. All three histories first reach
a peak of two infectious people on day 2.

Use `epidemic_trajectory(result; quantity=:incidence, times=0:6)` for new
episodes in successive daily intervals. Each interval excludes its left
endpoint and includes its right endpoint. A contributes twice in two
histories. Use `outbreak_distribution(result, :peak_time)` to find the
first peak in each history before summarizing. A day when the average
curve peaks need not be the most common peak day.

## Browse the same draw across panels

```@example linked
CairoMakie.activate!(type="image/png")
explore(result; draw=1, time=4.2)
```

The first draw has B as the source of A's second episode. A single
outbreak has a single assigned source even though the source probability
across outbreaks is below one. The map and timeline show the same people.
Arrows identify transmission events. Branches in the genealogy trace
sampled sequences to shared ancestors and can predate transmission.

CairoMakie produces a still image. In a running Julia session, load
GLMakie and call `explore(result)` to move the sliders. WGLMakie can show
the figure in a connected notebook. Changing the selection updates the
five views of that outbreak. The posterior panel continues to summarize
the same draws. A source question selects its recipient and episode by
default. When a model averages over sources, pass `explore(examples)` to
see the links sampled for each illustration. The heading records their
origin. Moving through time keeps those links fixed.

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
at an open circle and ends it at a filled circle. In a pilot plot a
heavier outline marks the selected plan.

## Read on a small screen

Filter the roster to the people the reader needs to compare. Stack
alternative histories in one column with `plot(examples; columns=1)`.
For a dark background, increase the contrast of the labels. This example
keeps the selected person's timeline aligned with the probability bands.

```julia
with_theme(theme_dark(); textcolor=:gray90) do
    stateplot(result; people=[1, 2], person=1, examples, size=(390, 960))
end
```
