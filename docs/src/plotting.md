# See what a history means

A total can stay the same while the people who make up that total
change. Start with one history. Look at each person's periods of
illness, the count on each day, and where the same people were on a
particular day.

Pathogen provides **plot recipes**, instructions that tell a plotting
package how to display a model object. The examples below use
[Plots.jl](https://docs.juliaplots.org/stable/). Install it in your
analysis environment or use [the documentation project](examples.md).

```@setup plots
# Keep a separate vector image with an alternative text description.
function manual_figure(name, description)
    file = "figures/" * name * ".svg"
    mkpath(joinpath("docs", "build", "figures"))
    savefig(joinpath("docs", "build", file))
    HTML("""<img alt="$(description)" src="$(file)" loading="lazy">""")
end
```

## Follow the same person through two infections

Four people start susceptible. Person 1 is infected on day 1, recovers
on day 4 and acquires a second infection from person 2 on day 6.25.
Person 4 is susceptible throughout. A circle at the beginning of an
infectious period identifies an acquisition. In a model with a latent
period, the acquisition would occur before infectiousness begins.

```@example plots
using Pathogen, Plots, StableRNGs
gr(; size=(720,300), linewidth=2, gridalpha=0.12)
graph = DiseaseGraph(:SIS)
h = History(graph, fill(:S,4), (0,12), [
    Event(1,1,:acquire,1),    Event(2,2,:acquire,2),
    Event(3,3,:acquire,3.25), Event(4,1,:recover,4),
    Event(5,1,:acquire,6.25), Event(6,3,:recover,8.5),
    Event(7,2,:recover,10.25)
])
plot(h, 1:4; xlabel="Day")
manual_figure("sis-history", "Four rows show two infections for person 1, one each for people 2 and 3 and none for person 4.") # hide
```

The second argument selects people by their row numbers. For example,
`plot(h, [4,1])` places the person with no acquisitions first. The
horizontal lines show time spent in each state. A state entered exactly
at the end of follow-up has no visible duration. Query
`state_at(h, i, 12)` for the last state of person `i`.

## Add one possible transmission network

Suppose 1 infected 2, who went on to infect both 3 and 1. These are
assumed links for the illustration. Several other networks can explain
the same dates.

```@example plots
first_case = EpisodeID(1,1)
second = EpisodeID(2,2)
third = EpisodeID(3,3)
again = EpisodeID(1,5)
links = [Transmission(first_case, nothing), Transmission(second, first_case),
         Transmission(third, second), Transmission(again, second)]
plot(h, links; xlabel="Day")
manual_figure("sis-transmission", "An outside infection of person 1 leads to person 2. Person 2 transmits to person 3 and back to person 1.") # hide
```

Read each vertical line from the hollow circle at the source to the
filled circle at the recipient. A diamond marks an infection from
outside the roster. The first and last infections of person 1 have
different event IDs. Follow the lines from left to right to see how
transmission can pass back to a former source.

Someone already infected at entry can be a source. Their initial
episode has no dated acquisition or diamond in the plot. A diamond
marks a new episode with an external source, which can include someone
missing from the roster. For tied dates in a one-pass history, a filled
circle within a larger ring can mark someone who both acquired and
transmitted at the same time. Vertical lines can overlap at a tie.
Check the recorded pairs in `links` for the exact assignments.

To show only some people, use `plot(h, [1,3]; transmissions=links)`.
A triangle marks infection from a person omitted from the picture.
Pathogen checks that every link identifies an eligible episode in
the complete history. The plot cannot check a model's rate assumptions.
Use [replay](histories.md) for that check.

## Compare counts with a map

```@example plots
pop = Population(DataFrame(x=[0,2,1,2], y=[1,2,0,0]))
curve = plot(h; xlabel="Day", yticks=0:4, legend=:outertop, legend_column=2)
vline!(curve, [5]; color=:black, linewidth=1, label="")
snapshot = plot(pop, h, 5; title="Day 5", legend=:outertop, legend_column=2)
plot(curve, snapshot; size=(760,300))
manual_figure("counts-and-map", "Two people are infectious on day 5. The map shows that these are people 2 and 3.") # hide
```

On day 5, people 2 and 3 are infectious. People 1 and 4 are susceptible.
One of these has already had an infection. A map of current state alone
cannot distinguish them. The coordinates `x` and `y` in `Population`
only affect risk if the rate function uses them.

## Show reproduction through time

An [instantaneous estimate](reproduction.md) describes current conditions
for transmission. A **cohort** groups episodes that began in the same
interval. Following a cohort tells us how many recipients those episodes
directly infected by the end of observation. Use different axes for the
two questions.

The [plotting example](../examples/reproduction/curves.jl) accepts the
summary tables returned by `estimate_Rt` and `cohort_reproduction`.
The [simulation](../examples/reproduction/change.jl) starts with eight
infections and reduces contacts on day 15. The dashed horizontal line
marks one secondary infection per primary case on average. Read both
panels as they would have appeared with follow-up through day 20.

```@example plots
include("docs/examples/reproduction/change.jl")
include("docs/examples/reproduction/curves.jl")
sim, entry = ChangingContacts.outbreak()
rt = estimate_Rt(sim, 0:20, Exponential(5.0);
                 window=7, prehistory=entry, prior=Gamma(2,0.5))
groups = cohort_reproduction(sim, 0:5:20; cutoff=20)
windows = ReproductionFigures.instantaneous(rt; xlabel="Window end (day)")
observed = ReproductionFigures.cohorts(groups; xlabel="Cohort end (day)")
plot(windows, observed; layout=(2,1), size=(740,540))
manual_figure("reproduction", "The first estimates of instantaneous reproduction are above one. The cohort for days 16 to 20 has one recorded child across 18 episodes. Nine are still active on day 20.") # hide
```

Each point sits at the **end** of its interval. Vertical bars show
the lower and upper limits returned by the calculation. A single
simulated transmission network has fixed offspring counts. The
second panel therefore has points without visible intervals. With
fitted networks, the bars describe uncertainty among draws that
contain the cohort.

The diamond at day 20 represents one direct recipient across 18
episodes, or **0.056 per episode**. Nine of the 18 are still infectious.
Change only `cutoff=20` to `cutoff=45` to give the same episodes another
25 days of follow-up. The point rises to **0.56** and becomes a circle.

Before sharing either figure, read the underlying table.

- Missing estimates, windows supported only by the prior and empty
  cohorts leave gaps. Explain the gaps and use `rt.status` to check why
  numbers are missing. A window with only introductions can still
  provide evidence if earlier infections could have led to local cases.
- In the first panel a diamond means that only some retained histories
  provided information beyond the prior. In the second panel a diamond
  means at least one episode was still active at the cutoff in at least
  one history. More follow-up may reveal additional children.
- For a fit, show `groups.nonempty` next to the figure when the presence
  of a cohort is uncertain. Short follow-up and uncertain dates affect
  how the results should be interpreted. See [reproduction over time](reproduction.md).

## Adapt the display for your readers

State curves have both colours and line patterns. Maps also use distinct
marker shapes. These choices follow [Okabe and Ito's advice on colour
vision](https://jfly.uni-koeln.de/color/) to make categories recognizable
without relying on hue. Standard state names keep their colours across
the presets. The nine default colours each have a
[contrast ratio](https://www.w3.org/WAI/WCAG22/Understanding/non-text-contrast.html)
of at least 3 to 1 against solid white or solid black. This checks
a line against the background. Two lines crossing one another can
still be hard to follow. A graph can use longer names, local labels
and its own colours.

```@example plots
course = DiseaseGraph([:at_risk, :ill], [
    Transition(:fall_ill, :at_risk, :ill; acquisition=true),
    Transition(:recover, :ill, :at_risk)
]; infectious=[:ill],
   labels=Dict(:at_risk=>"At risk", :ill=>"Currently ill"),
   colors=Dict(:at_risk=>"#45596C", :ill=>"#A43C0E"))
example = History(course, [:at_risk, :at_risk], (0,5),
                  [Event(1,1,:fall_ill,1), Event(2,1,:recover,4)])
plot(example, :ill; xlabel="Day", yticks=0:2, ylim=(-0.1,2),
     linestyle=:solid, linewidth=3)
manual_figure("custom-states", "One person is ill during days 1 to 4. The count is zero before and after.") # hide
```

One person is ill from day 1 until day 4. For a one-pass fit, try
`plot(fit, :I, times; bychain=true)` to compare chains. The band fill
identifies the state. Each outline uses the colour and line pattern of
the corresponding chain trace. The labels identify the chains in print.

For many states, draw a few
at a time or use a separate panel for each state. Line styles, colours
and markers eventually repeat. Check a grayscale copy at the intended
print size. Use higher contrast against a dark background and supply
a short description of the pattern and its meaning for screen readers.

### Can you still read the links in one colour?

On a dark background, choose a light `linkcolor` for the vertical
connections, marker outlines and filled symbols. Set `sourcefill`
to the background colour to keep the source end hollow. To check
that the state patterns carry the meaning on their own, also set
`linecolor` to white.

```@example plots
plot(h, links; xlabel="Day", background_color=:black, foreground_color=:white,
     linecolor=:white, linkcolor=:white, sourcefill=:black)
manual_figure("sis-contrast", "Dashed white lines mark susceptibility. Solid lines mark infectious periods. Hollow circles mark sources and filled circles mark recipients on the linked timeline.") # hide
```

Check the link at day 6.25. The open circle on row 2 and filled
circle on row 1 show the return transmission from person 2.

## Plot estimates across chains

Here the history is fixed. We estimate the recovery rate from three
recoveries and the total time infectious. The uncertainty in the rate
remains even when the history is known.

```@example plots
model = EpidemicModel(ILM, graph, pop, h.initial, h.window,
                      (acquire=0.2, recover=RateFormula(:recovery)))
fit = MCMC(model; hidden=Int[], parameters=(recovery=0.25,),
           priors=(recovery=Gamma(1,1),))
rng = StableRNG(63)
start!(rng, fit, 2; history=h)
iterate!(fit, 200; moves=(RateGibbs(:recovery),), save_every=2)
plot(:recovery, fit; ylabel="Recovery rate per day")
manual_figure("recovery-traces", "Two chains give different draws of a recovery rate at every second sweep, up to sweep 200.") # hide
```

A **trace** shows the sequence of sampled values. Here each chain
contributes 100 recovery rates. The horizontal axis uses the actual
sweep numbers 2, 4, …, 200. The initialization is omitted by default.
Compare centres, variation, slow drift and agreement between chains,
then check [numerical diagnostics](diagnostics.md). A short trace
illustrates the call. For a harder example see the
[network notebook](../examples/sir/sir.ipynb).

With uncertain histories, `plot(fit, :I, 0:0.25:12; credibleinterval=0.90)`
draws a **pointwise credible band**. At each time it shows the central
90% of sampled counts. The entire history need not fit inside that
band with probability 90%. `burnin` counts saved states to discard,
including the initial state. `thin` selects every so many retained
draws. Neither argument changes the sampler.
