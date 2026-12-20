# What happened between two tests?

Two negative tests weeks apart leave room for a brief positive period.
The longer the gap, the more room there is for the marker to appear and
disappear again. We will answer this question using visits to bighorn sheep,
then add dependence between members of a household.

**Panel data** follow the same individuals at a series of visits. Start by
writing down the state that the test actually measures. In these examples
positive and negative describe a detectable marker. We assume that testing
classifies that state perfectly. Infection, symptoms and the ability to pass
an infection to someone else can all have different timelines.

```@contents
Pages = ["panels.md"]
Depth = 2
```

## Repeated visits to bighorn sheep

[Wagler and colleagues](https://doi.org/10.5281/zenodo.21270906) recorded
662 test results on 176 animals in four herds. We condition on each animal's
first result. The 45 animals tested only once contribute no follow-up
interval. That leaves 617 visits on 131 animals and 486 intervals. The shortest
gap is 67 days and the longest is 2,190 days.

| Starting result | Next negative | Next positive |
|:--|--:|--:|
| Negative | 328 | 57 |
| Positive | 46 | 55 |

How many of those **328** negative-to-negative intervals might contain
a positive period? Set time in years. Use a rate ``a`` for the marker to
appear and ``b`` for it to clear. Under a **constant rate**, the waiting
time to a transition has an exponential distribution. The mean waiting
time for appearance is ``1/a`` years while negative.

```julia
marker = DiseaseGraph([:negative, :positive], [
    Transition(:appear, :negative, :positive; acquisition=true),
    Transition(:clear, :positive, :negative)
])
```

We mark the start of each positive period as an acquisition so we can count
it with `ever`. The model treats the animals as independent, uses common
rates across herds and ages, and conditions on the visit times. If the chance
of sampling an animal depends on its current status, that last assumption
needs revisiting.

### Match the panel likelihood in R

The **likelihood** is the probability of the recorded outcomes under proposed
rates, viewed as a function of those rates. Its logarithm makes contributions
from successive intervals add. R's [msm](https://cran.r-project.org/package=msm)
fits this observation design directly. Its **generator** gives one transition
rate per off-diagonal cell and the negative total exit rate on each diagonal.

The [R script](../examples/sheep/compare.R) creates `visits`, one row per
observation with each animal's time measured in years from its first visit.

```r
Q <- rbind(c(-0.5, 0.5), c(1, -1))
fit <- msm::msm(state ~ year, subject = id, data = visits, qmatrix = Q,
                control = list(reltol = 1e-12, maxit = 1000))
msm::qmatrix.msm(fit)
```

In Pathogen, `follow` builds a one-animal process with the observed starting
state. With no later test supplied, `conditional_status` gives the probability
of each possible end state. The script looks up the observed one and adds
its log probability. This sums over every possible number and timing of
unseen transitions. No Monte Carlo approximation is needed.

```@example sheep
include("docs/examples/sheep/visits.jl")
data = SheepVisits.intervals()
first(data, 3)
```

```@example sheep
rates = (appear=0.417623466, clear=1.195666437)
SheepVisits.log_likelihood(data, rates)
```

| Rates per year, appearance and clearance | R msm 1.8.2 | Pathogen |
|:--|--:|--:|
| 0.5 and 1 | −240.369130 | −240.369130 |
| 0.417623 and 1.195666 | −237.515647 | −237.515647 |

The second row uses the rates estimated by `msm`. **Maximum likelihood**
chooses the rates that give the observed visits the largest likelihood.
This comparison checks the probability calculation at shared rates.
For this simple panel, `msm` supplies the optimizer and uncertainty estimates.
Pathogen lets us ask a further question about each entire path.

### Condition on a later negative

Pass the second test to the filter. The `negative` visit is evidence about
both the test date and earlier times. `ever` and the final state can disagree.

```@example sheep
year = SheepVisits.follow(:negative, 1.0, rates; negatives=[1.0])
(positive_at_followup=year.states[:positive], ever_positive=year.ever)
```

```@example sheep
SheepVisits.hidden_periods(data, rates)
```

On average, the fitted chance of a positive period is **10.82% per gap**
for the 328 negative-to-negative gaps. The fitted model predicts about
35.5 **intervals containing at least one positive period**. The same
animal can contribute several such intervals. Among the 57 animals
tested at least twice with all results negative, the chance of at least
one positive period between first and last capture averages **35.64%
per animal**. These figures assume common rates and capture times
that give no extra information about the animal's state.

!!! note "Check this result independently"
    With ``r = a+b`` and gap ``t`` years, the chance of returning to negative
    from negative is ``P_{00}(t) = 1 - a(1-\exp(-rt))/r``. The probability of
    never leaving negative is ``\exp(-at)``. Every such trajectory ends negative,
    so the conditional probability of an unseen positive period is
    ``1-\exp(-at)/P_{00}(t)``. For an animal with several negative visits,
    multiply the conditional probabilities of no episode over its gaps
    and take the complement.

These values condition on fitted rates. They omit uncertainty in those
rates and depend on the two-state model. They cannot distinguish continued
carriage with an imperfect test from clearance followed by reacquisition.
An explicit [observation law](surveillance.md) can describe imperfect tests.

[Julia script](../examples/sheep/visits.jl) · [Observed intervals](../examples/sheep/intervals.csv) · [Source notice](../examples/sheep/NOTICE.txt) ·
[R comparison](../examples/sheep/compare.R) · [Data and attribution](datasets.md)

## When the other person matters

How much can two household swabs tell us about association between two
people's results? The [UK household study](https://doi.org/10.7554/eLife.70767)
recruited households following a positive community test. Restrict the
question to the two scheduled follow-up swabs in complete two-person
households. Both members must have a result on the same date at each visit.
Of 41 households of size two with both people listed, 39 meet those requirements.
The first visit defines day zero. The gap was seven days for 36 households
and eight days for three.

**Selection matters.** The index case is the person whose community test
led to recruitment. That does not establish who was infected first.
Fifteen contacts were PCR positive at the first follow-up, three at the
second, and all three had been positive at the first. The study used
additional evidence including antibodies. Ten contacts negative on both
swabs had other evidence of infection. We study a pair of PCR results.
We cannot recover a household transmission rate from these results alone.

### Compare the same model two ways

Give each negative person a baseline rate of 0.005 per day of becoming
positive. Add ``\beta`` while their partner is positive. Positivity clears
at rate 0.20 per day. These are illustrative assumptions. We hold the
baseline and clearance rates fixed to see what the data say about ``\beta``.

1. Treat one household as a four-state process. `PN` means the index
   person is positive and the contact is negative. At the first visit
   condition on the observed pair. At the second visit use the probability
   of its recorded pair, summing over everything that could have happened
   in between.
2. Give each person a row. Only a partner can contribute to the extra
   rate. Fit the paths with the two endpoint states fixed. This version
   lets us inspect the hidden histories and extend the design to households
   of different sizes.

The first method is useful for checking the second. R's
[expm](https://cran.r-project.org/package=expm) computes the matrix exponential
``\exp(Qt)``. Row ``i`` of this matrix gives the end-state probabilities
after time ``t`` when starting in state ``i``.

```@example household
include("docs/examples/households/pairs.jl")
HouseholdPCR.probabilities(:PN, 7, 0.02)
```

```@example household
HouseholdPCR.compare()
```

The Julia script checks the values below against the R calculation.
**Prior** means the distribution over plausible rates before adding these
pairs of swabs. A prior with a larger mean places more weight on higher rates.

| Quantity | R expm 1.0.1 | Pathogen |
|:--|--:|--:|
| Log likelihood at ``\beta=0`` | −21.2730 | −21.2730 |
| Log likelihood at ``\beta=0.02`` | −20.9718 | −20.9718 |
| Posterior mean with exponential prior mean 0.02 per day | 0.01921 | 0.01921 |
| Posterior mean with exponential prior mean 0.10 per day | 0.04680 | 0.04680 |

R uses adaptive numerical integration over the rate. Julia uses
Gauss–Laguerre quadrature, a weighted sum at rates chosen for an exponential
prior. The two posterior means differ substantially across priors. The
24 contacts who started negative all remained negative at their
second swab. The likelihood at 0.02 per day is only about 1.35 times the
likelihood at zero. The model fixes the background and clearance rates
and restricts `beta` to a nonnegative increase. The continuous prior gives
exactly zero probability to **no increase**. A positive posterior mean
or an interval above zero therefore cannot by itself establish a partner
effect. Shared exposures, time since onset and how the household entered
the study could also explain associations between tests.

### Fit the individual paths

```julia
using Pathogen, Statistics
import MCMCDiagnosticTools as Diagnostics
include("docs/examples/households/pairs.jl")
draws = HouseholdPCR.sample_paths(; scale=0.02, chains=4, warmup=1600, draws=8000)
rates = hcat([d.beta for d in groupby(draws, :chain)]...)
reference = HouseholdPCR.posterior_mean(HouseholdPCR.pairs_table(), 0.02)
(sampled=mean(rates), reference=reference, mcse=Diagnostics.mcse(rates; kind=mean),
 rhat=Diagnostics.rhat(rates), bulk=Diagnostics.ess(rates; kind=:bulk))
```

In `individual_fit`, `positive` is the only state allowed to contribute
to a partner's rate. A sparse matrix contains the 78 directed partner
relationships. The process continues until day eight for everyone.
A day-seven visit leaves the final day unconstrained, so integrating over
that day contributes probability one. For the history columns,
`sample_paths(; person=2)` stops the summary at that person's second
swab. The rate draws use all 39 households. The code above also reports
the Monte Carlo standard error (MCSE), the expected sampling variability
of the estimated mean. See [diagnostics](diagnostics.md) for how to read
the chain agreement and effective sample size.

Each sweep attempts eight randomly selected person updates, followed by
one rate draw. A **sweep** is one execution of the whole chosen schedule.
A person can be selected more than once or skipped in a sweep.
`ConditionalPath` uses the partner's history and the second swab while
redrawing a path. `RateGibbs` then uses the current source labels to
distinguish background from partner-associated appearances. These labels
describe the model's terms. The data do not establish a route of infection.
Compare the mean of the `beta` draws and its Monte Carlo error with the
four-state calculation before extending the model.

[Julia script](../examples/households/pairs.jl) · [Paired counts](../examples/households/uk_pcr_pairs.csv) · [Source notice](../examples/households/NOTICE.txt) ·
[R comparison](../examples/households/compare.R) · [Sampling choices](choosing.md)
