# Choose what to show

A [posterior result](posterior.md) describes uncertainty about an outbreak.
A complete history illustrates one possible explanation. Keep all its
dates, links and samples together when comparing explanations.

Use `epidemic_trajectory(fit)` for prevalence at each time and
`epidemic_trajectory(fit; quantity=:incidence)` for new episodes in each
interval. Use `outbreak_measures(history)` to distinguish people from episodes.
A person who recovers and becomes infected again contributes two episodes.
The peak of an average curve can differ from the average of the individual peaks.

Use `transmission_probabilities(fit)` to compare possible sources and
`realizations` to select entire networks. A collection of likely arrows
may imply contradictory dates. Label the origin of any reconstructed links.

## Follow one possible explanation

In the first teaching history A infects B, recovers, then acquires infection
from B. In the third history A's second episode comes from outside. The
sampled histories keep time, state and ancestry together. The frequencies
in these deliberately chosen illustrations have no inferential meaning.

```@example linked
using Pathogen, CairoMakie, Random
CairoMakie.activate!(type="svg")
include("docs/examples/questions/answers.jl")
fit = QuestionExamples.competing_histories()
answer = posterior(fit, EpisodeCount(1); burnin=0)
rows = selected_histories(answer)
first_outbreak = saved_outbreak(answer, rows[1])
other_outbreak = saved_outbreak(answer, rows[3])
fig = Figure(size=(1050, 720))
for (column, outbreak) in enumerate((first_outbreak, other_outbreak))
    timeline = timelineplot!(fig[1,column], outbreak; labels=answer.labels, person=1, episode=2)
    if column == 1
        Legend(fig[3,1:2], timeline; orientation=:horizontal, framevisible=false)
    end
    transmissionplot!(fig[2,column], outbreak; labels=answer.labels, person=1, episode=2)
end
fig
```

The two panels in each column describe the same outbreak. A transmission
arrow identifies who infected whom. Branches in the genealogy trace sampled
lineages back to shared ancestry. A branching time can predate transmission.

```@example linked
fig = Figure(size=(1040, 440))
locationplot!(fig[1,1], first_outbreak; population=fit.model.population, time=4.2)
genealogyplot!(fig[1,2], first_outbreak; labels=answer.labels, time=4.2)
fig
```

## Compare the record with a possible history

```@example linked
fig = Figure(size=(980, 680))
processplot!(fig[1,1], fit.model)
evidenceplot!(fig[1,2], fit)
epidemicplot!(fig[2,1], answer; examples=2)
epidemicplot!(fig[2,2], answer; quantity=:peak_time)
fig
```

The first two panels describe the study design and what was recorded.
The lower panels summarize the histories. A pointwise interval describes
uncertainty at one time. Its upper edge need not follow a possible history.

## Browse the same draw across panels

```@example linked
CairoMakie.activate!(type="png")
explore(answer; draw=1, person=1, episode=2, time=4.2)
```

CairoMakie produces a still image. With a running Julia session, load
GLMakie and call `explore(fit)` to move the sliders. WGLMakie can display
the same figure in a connected notebook. Changing a selection updates the
five views of that outbreak. The posterior panel continues to summarize the
same set of draws. To use reconstructed sources, pass the examples you
already selected with `realizations`. Browsing a marginal fit alone leaves
unassigned sources unassigned.

Keep the numerical summary and the identity of each selected history with
any figure you share. For print, use `save("outbreak.pdf", fig)`. SVG works
well for lines and text. PNG keeps dense plots small in notebooks.
