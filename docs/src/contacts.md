# What counts as close contact?

The same two people can meet many times, or meet once and stay together.
Which pattern matters for transmission? Data from a proximity sensor
give us both a count of encounters and a duration. Each is a possible
**covariate**, a measured quantity we use to explain differences in risk.

We use measurements from six members of one household in [a rural
Kenyan study](https://doi.org/10.1140/epjds/s13688-016-0084-2). The
sensors recorded encounters over three days. We total both measurements
for each of the 15 pairs. This gives a fixed contact pattern for the
exercise. We treat it as representative over the model's five days.

!!! note "The contacts are real. The outbreak is invented."
    The study measured proximity. Every infection, recovery and
    transmission question below belongs to a hypothetical example.
    The rates have no clinical interpretation.

## One possible infection, two possible sources

Suppose E and F are infectious when A acquires infection. Only those
two can be the source in our model. The sensors recorded 152 encounters
between A and E, lasting 80.7 minutes in all. A and F had 132 encounters,
but spent 112.7 minutes together.

```@raw html
<div class="pg-lab" data-activity="contacts"></div>
```

Assigning risk in proportion to counts gives E a probability of
``152/(152+132) \approx 53.5\%``. Using total time gives E only
``4840/(4840+6760) \approx 41.7\%``. Either assignment is quite uncertain.
Naming the single most likely source would hide how much it depends on
the measurement we chose.

### Put counts and time on comparable scales

For each pair, divide its encounter count by the mean count of the 15
pairs. Call the result ``C_{ji}``. Do the same with total seconds to get
``D_{ji}``. A pair with twice the average duration has ``D_{ji}=2``.
The mean is 91 encounters and 4,224 seconds per pair. In the model
infectious person ``j`` adds

```math
w_{ji}=x C_{ji} + y D_{ji}
```

to the daily rate of infection for susceptible person ``i``.
Now ``x+y`` is the rate per day for a pair average on both measures.
Set ``x+y=0.1`` and move the slider to change the share ``x/(x+y)``.

## Use the whole roster

In this [SIR model](histories.md), E is infectious at entry. F acquires
infection on day 1 and A on day 2. E, F and A leave the infectious
state on days 3, 4 and 5. B, C and D stay susceptible through day 5.
There is no outside infection after entry. We know the dates in this
exercise and use the same fixed window in every calculation.

```@example sensors
using Pathogen, Statistics, LinearAlgebra, StableRNGs
using Distributions: Gamma
include("docs/examples/contacts/weights.jl")
C,D = ContactMeasures.weights()
mask = triu(trues(6,6),1)
cor(C[mask],D[mask])
```

The correlation is about 0.89. Pairs with many encounters also tend
to spend more time together. The two covariates can distinguish E from
F in this example, but separating their contributions to risk with
only two infection dates is difficult.

```@example sensors
ContactMeasures.compare()
```

The log likelihood in the last column scores the **whole history**.
Both infection dates contribute. So does time at risk for B, C and D.
The [R calculation](../examples/contacts/compare.R) checks exposure
by adding the rates over five one-day intervals. Each interval has a
constant set of infectious and susceptible people in this example.
For count shares 0, 0.5 and 1, EpiILMCT 1.1.9 gives log likelihoods
of −14.85395, −14.71750 and −14.58586. It takes the weighted contact
matrix directly in `as.epidat`. We use the same three matrices in Julia.

The script also lets you check the pair totals against the source.
After [downloading the original ZIP file](https://sociopatterns.org/assets/data/scc2034_household_contact_dataset.zip),
open R in `docs/examples/contacts` with EpiILMCT installed. Run
`source("compare.R")` and then
`verify_contacts("scc2034_household_contact_dataset.zip")` with the path
to your download. The function checks all 15 rows.

## Estimate the two contributions

Keep the dates fixed and let the rates vary. Use independent Gamma
priors with shapes ``a`` and ``b`` and a common scale of 0.05 per day.
With ``a+b=2``, the prior mean of ``x+y`` stays at 0.1. Changing the
shapes moves prior weight between the two explanations.

```@example sensors
model,h = ContactMeasures.outbreak()
priors = (x=Gamma(1,0.05), y=Gamma(1,0.05))
problem = InferenceProblem(model; fixed_paths=h, parameters=(x=0.05, y=0.05), priors)
plan = recommend(StableRNG(1633), problem, InfectedBy(1, 5); chains=4,
                 pilot=(refine=1, warmup=4, sweeps=8, batches=2))
display(plan)
nothing # hide
```

A is person 1 and E is person 5. The planner selects a joint
[rate update](sampling.md) because the two rates enter as a sum of
nonnegative terms, the histories are fixed and the priors have the
required form. It averages conditional probabilities for the link
from E to A. There is no need to draw a source each time. With missing
infection dates, we would also need to update the histories.

```julia
fit,plan = ContactMeasures.fit_rates()
display(posterior_estimates(fit,plan))
```

`fit_rates` prepares four starts and
samples the rates. Here we also have an exact check for the probability
that E infected A. We can use it to test the fit.

```@example sensors
[(prior_count_share=a/2, from_E=ContactMeasures.exact(a,2-a))
 for a in (0.5,1.0,1.5)]
```

With `fit_rates(; draws=4000)`, seed 1634 and equal prior shapes,
the four chains together gave **48.10%**. The calculation above gives
**48.11%**. The estimated [Monte Carlo standard error](diagnostics.md),
the uncertainty from running a finite number of draws, was 0.027
percentage points. The closeness checks the calculation under these
assumptions. It gives no evidence that the assumptions fit any real
outbreak.

Even after using the dates, E's probability changes from about 45% to
51% across these priors. A precise calculation of this probability cannot
settle which contact measure better predicts infection. More cases where
frequency and duration point in different directions could help.

!!! tip "Check the calculation by hand"
    For each ordered pair, multiply its weight by the days for which the
    source is infectious and the recipient is susceptible. Summing gives
    exposures ``e_C=38.35165`` and ``e_D=39.21875`` weighted pair-days.
    The survival part of the likelihood is
    ``\exp(-x e_C-y e_D)``. Multiplying by this factor changes the two
    prior rates (inverse scales) from 20 to ``r_x=20+e_C`` and
    ``r_y=20+e_D``. The recovery terms are constant in ``x,y``.

    The two infection rates contribute
    ``w_{EF}(w_{EA}+w_{FA})``. To ask whether E infected A, keep just
    ``w_{EF}w_{EA}`` in the numerator. Average numerator and denominator
    **separately** under the independent Gamma laws with the new rates,
    then take their ratio. Use ``E[x^2]=a(a+1)/r_x^2``,
    ``E[y^2]=b(b+1)/r_y^2`` and ``E[xy]=ab/(r_xr_y)``. This is the
    calculation in `ContactMeasures.exact`.

[Julia script](../examples/contacts/weights.jl) ·
[Pair totals](../examples/contacts/pairs.csv) ·
[Source and CC0 notice](../examples/contacts/NOTICE.txt) ·
[Study and exclusions](datasets.md)
