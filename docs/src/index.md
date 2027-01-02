# What happened between observations?

A child tested negative on Monday and again on Friday. Could they have
been infectious on Wednesday? What if a classmate became ill on Thursday?

Pathogen.jl lets you ask these questions about individuals. Describe how
people acquire infection, how they progress through illness and how you
observe them. Simulate an outbreak or fit the model to records. Estimate
when an infection might have occurred, who could have passed it on and
how likely it was to go unrecorded.

```@raw html
<div class="pg-welcome">
<a href="start.html"><div class="pg-upper">Start here</div><strong>Fit your first outbreak</strong><span>Begin with a test result that has an exact answer.</span></a>
<a href="atlas.html"><div class="pg-upper">Interactive</div><strong>See how the sampler moves</strong><span>Change test accuracy, reverse a transmission or follow reproduction through time. The presentation also works offline.</span></a>
<a href="decisions.html"><div class="pg-upper">Design an analysis</div><strong>Choose a model for your data</strong><span>Work from a roster, visits, reports, links or sequences.</span></a>
<a href="migration.html"><div class="pg-upper">Existing users</div><strong>Move to version 0.6</strong><span>Check the time window, meaning of the first event and choice of model.</span></a>
</div>
```

## Find an analysis

| What do you want to learn? | Where to begin |
|:--|:--|
| Did someone ever acquire infection? Are they infectious today? | [Repeat infections and missed visits](../examples/sis/sis.ipynb) |
| Does silence mean there was no illness? | [Severity, delays and surveillance gaps](../examples/progression/progression.ipynb) |
| Who could have infected a particular person? | [Four possible networks with two dates](../examples/attribution/attribution.ipynb) |
| Can the same reports support different chains of transmission? | [Source probabilities for three cases](../examples/sir/sir.ipynb) |
| Do many short encounters matter more than a few long ones? | [Household contact sensors](contacts.md) |
| Can a model match the total and still miss the pattern? | [Daily staff onsets](../examples/onsets/onsets.ipynb) |
| Do the dates support a link between children at the same address? | [Hagelloch measles](../examples/hagelloch/hagelloch.ipynb) |
| Was a plant infectious a week before its first positive inspection? | [Tomato spotted wilt virus](../examples/tomato/tomato.ipynb) |
| Can samples from one person share ancestry through someone unsampled? | [Follow one lineage](genetics.md) and [fit a model with sequences](../examples/phylo/phylo.ipynb) |
| How does the duration of infectiousness affect household outbreaks? | [Final counts from Dutch households](cokids.md) |
| Could a reporting threshold change which group looks more affected? | [Compare two groups travelling together](voyages.md) |
| Did the model miss an early concentration of deaths? | [Check the outcomes in an admission register](endpoints.md) |
| Which infection dates and links can matching sequences resolve? | [Reconstruct a simulated outbreak of 30 cases](reconstruction.md) |
| Has transmission fallen below replacement? | [Instantaneous and cohort reproduction](reproduction.md) |
| Which sampler is appropriate for my study? | [Choose updates](choosing.md) and [check the answers](diagnostics.md) |

## How to read the guide

Start with [two people and three visits](first-study.md). Follow the same
observations through simulation, fitting and a comparison of possible sources.
Each [worked notebook](examples.md) includes its data. Read the illustrated
pages here or download a single notebook to run the analysis locally.

The **roster** is the set of people, animals or plants under study. A
**history** records each change in disease state. An **observation** is
what a surveillance system actually records. Keep all three separate.
A negative result, a missed visit and a person who was never covered
supply different information.

A Bayesian analysis combines a model for the outbreak, a model for the
observations and prior information about uncertain quantities. The result
is a **posterior distribution** over histories and parameters. A sample
from this distribution is called a **draw**. Different draws can give
different explanations of the same outbreak. The
[guide to estimates](estimation.md) shows how to turn these draws into
answers. [Choose a posterior question](questions.md) to see which
histories contribute to each answer.

To understand a proposal, [step through a reversal](sampling.md), then
[follow the change through the code](sampling.md#Follow-one-reversal-through-the-code).
The [history of the samplers](sampler-history.md) traces these methods
through the epidemic and phylogenetic literature.

For a classroom demonstration, open the [interactive presentation](../presentation.html).
Try the [worked notebooks](examples.md), check a
[four-person likelihood by hand](likelihood.md) or review the
[data sources and licences](datasets.md).

## About Pathogen.jl

Justin Angevaare, Zeny Feng and Rob Deardon describe the original models
in the [Journal of Statistical Software](https://doi.org/10.18637/jss.v104.i04).
The manual covers the 0.6 interface, including recurrent histories,
observation models and inference without explicit sources.
[Source code](https://github.com/jangevaare/Pathogen.jl) ·
[Report an issue](https://github.com/jangevaare/Pathogen.jl/issues) ·
[Julia reference](api.md)
