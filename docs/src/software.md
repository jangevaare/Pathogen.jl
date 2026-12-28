# Compare results with other software

First choose **one quantity** you can compute in both packages. Match
the data, calendar, units, conditioning and priors. Start with a probability
or log likelihood at fixed rates. Two chains can disagree because they
use different models or because one has barely moved. A fixed calculation
helps distinguish those possibilities.

| Your starting point | A useful comparison | What to match |
|:--|:--|:--|
| Individual infection and removal dates | [EpiILMCT](https://cran.r-project.org/package=EpiILMCT) | Log likelihood for a completely observed outbreak below |
| A contact matrix with measured pair weights | [EpiILMCT](https://cran.r-project.org/package=EpiILMCT) and R | [Count and duration](contacts.md) under the same fictional history |
| Repeated testing at irregular visits | [msm](https://cran.r-project.org/package=msm) | Probability of the next test result, conditional on the first [in bighorn sheep](panels.md) |
| Two household members under observation | [expm](https://cran.r-project.org/package=expm) | Probabilities of all four pairs of results [between two swabs](panels.md) |
| Calendar dates of admission | [incidence2](https://www.reconverse.org/incidence2/) | [Admission counts](endpoints.md) including days without admissions |
| Reports for two groups on one voyage | `dhyper` in base R | [Probabilities before and after a posting threshold](voyages.md) |
| Local cases and introductions | [EpiEstim](https://mrc-ide.github.io/EpiEstim/reference/estimate_R.html) | [Rolling estimates](reproduction.md) with common weights and prior, including a comparison on NSW notifications |
| Sample days and simulated sequences | [outbreaker2](https://cran.r-project.org/package=outbreaker2) | [Support for simulated parents](reconstruction.md) under two different models |
| A dated genealogy and aligned sequences | [phangorn](https://cran.r-project.org/package=phangorn) | [Likelihoods at fixed trees and clocks](genetics.md#Check-a-30-case-genealogy-in-R) |

## The same SIR likelihood in Julia and R

Suppose four people are under complete follow-up for six days. Person 1
is already infectious at the start. People 2 and 3 acquire infection on
days 1 and 2. The first three people leave the infectious state on days
3, 4 and 6. Person 4 stays susceptible. All infectious people contribute
the same rate ``\beta`` to each susceptible person. Each susceptible
person also has outside rate ``\epsilon``. Recovery occurs at rate
``\gamma`` per infectious person.

```@raw html
<div class="pg-lab" data-activity="exposure"></div>
```

**Person-time** measures how long people are exposed to the possibility
of an event. We have 9 susceptible person-days and 10 infectious
person-days. Each infectious and susceptible pair contributes to the
transmission pressure for as long as both qualify. Across the five
intervals, the numbers of such pairs are 3, 4, 3, 2 and 1. The last
interval lasts two days. That gives 14 pair-days.

The two infection rates just before those jumps are ``\beta+\epsilon``
and ``2\beta+\epsilon``. Three removals contribute ``3\log\gamma``.
The log likelihood including the time spent waiting for events is

```math
\log(\beta+\epsilon) + \log(2\beta+\epsilon) + 3\log\gamma
-14\beta-9\epsilon-10\gamma.
```

Notice the fourth person. Even with no recorded event, this person
contributes six susceptible days and ten pair-days. Removing them from
the roster changes the fitted model.

### Set up the data

In R the example uses a matrix of possible pairs, one for every pair
of distinct people. This describes who could contribute to whose rate.
We have no observed transmission links.

```r
W <- matrix(1, 4, 4) - diag(4)
data <- EpiILMCT::as.epidat(type="SIR", kerneltype="network",
    network=W, network.type="random", id.individual=1:4,
    inf.time=c(0,1,2,Inf), rem.time=c(3,4,6,Inf))
```

In Julia, construct the initial state and the five actual changes. We
can pass the same pair weights to `SourceRates`. The `ILM` model sums
over the possible transmission parents.

```@example known
using Pathogen, LinearAlgebra, DataFrames
import Pathogen: DiseaseGraph, replay
g = DiseaseGraph(SIR)
pop = Population(DataFrame(id=1:4))
W = ones(4, 4) - I
model = EpidemicModel(ILM, g, pop, [:I,:S,:S,:S], (0,6),
    (infection=SourceRates(0.1, 0.2 * W), removal=0.5))
history = History(g, model.initial, model.window, [
    Event(1, 2, :infection, 1), Event(2, 3, :infection, 2),
    Event(3, 1, :removal, 3),   Event(4, 2, :removal, 4),
    Event(5, 3, :removal, 6)
])
replay(model, history).epidemic
```

### Check rates and support

```r
EpiILMCT::loglikelihoodepiILM(data,
    control.sus=list(0.2, matrix(1,4,1), 1),
    delta=c(1,0.5), spark=0.1)
```

The scripts vary the three rates over eight combinations, including
zero outside pressure. The R script uses EpiILMCT 1.1.9. Both scripts
compare their scores with the expression above to within ``10^{-10}``.

```@example known
include("docs/examples/likelihood/sir.jl")
KnownHistory.compare()
```

The example starts the clock with the first infectious person and ends
at the final removal. It uses the full interval for the susceptible people
and includes the recovery density for person 1. Extending follow-up,
conditioning on the first **finite** follow-up event, scoring a particular
network or changing the infectious-period distribution would change this
comparison. See [how to choose the time window](histories.md).

[Julia script](../examples/likelihood/sir.jl) ·
[R script](../examples/likelihood/compare.R) · [EpiILMCT reference](https://cran.r-project.org/web/packages/EpiILMCT/refman/EpiILMCT.html#loglikelihoodepiILM)

## Run the paired examples

From a checkout run `julia --project=docs docs/examples/likelihood/sir.jl`.
[Run the examples](examples.md) shows how to set up this environment.
For an R comparison, install the named R package and change into the
example's directory.

- For the fixed SIR likelihood, run `Rscript --vanilla compare.R`.
- For [outbreaker2](reconstruction.md), open R, run `source("compare.R")`
  and call `compare()`. This fits four chains and takes longer.
- For [phangorn](genetics.md#Check-a-30-case-genealogy-in-R), first write
  the trees in Julia. Then run `Rscript --vanilla trees.R`.

Each example uses its own input files. R is optional and runs separately
from Julia.

Compare the meaning of estimated parameters before comparing their values.
A probability of infection during a day, a rate per susceptible day and a
probability conditional on the infection of a particular recipient are
three different quantities. In a model with constant rate ``h`` over a
day, the chance of at least one event is ``1-\exp(-h)``. That conversion
depends on the rate staying constant until the first event.
