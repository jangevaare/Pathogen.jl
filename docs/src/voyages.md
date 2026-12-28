# Which outbreaks enter the table?

A ship carries 2,264 passengers and 943 crew. Over the voyage,
72 passengers and 6 crew report gastrointestinal illness. Suppose
everyone had the same chance of reporting illness. Given 78 reports
in all, how often would the passenger group have the higher proportion?

- **46.3%** if we check every voyage with these denominators and this total.
- **0.50%** if we see only voyages where at least one group reaches 3%.

The difference comes from **selection**, the rule that determines
which records reach us. The smaller group has more variation in its
proportion under this model. It can more easily cross a high threshold by chance.

!!! note "Where the figures come from"
    The [US Centers for Disease Control and Prevention (CDC)](https://www.cdc.gov/vessel-sanitation/cruise-ship-outbreaks/earlier-outbreaks.html)
    developed the 2024 outbreak table, available free on its website.
    Use of these data and links implies no endorsement by CDC, ATSDR,
    HHS or the US Government. The probability calculation is our own.

## Move the threshold

Keep the total number of reports fixed. Move the threshold from 2% to
3%. Watch what happens to the middle of the distribution. Then increase
the passenger **odds** of reporting illness. Odds are the probability of
a report divided by the probability of no report. A passenger-to-crew
odds ratio of two means passenger odds are twice crew odds.

```@raw html
<div class="pg-lab" data-activity="voyages"></div>
```

At 3%, the threshold requires **68 passengers or 29 crew**. With 78
reports in total, that leaves two ways to qualify.

| Passenger reports | Crew reports | Who met the threshold? |
|:--|:--|:--|
| 0 to 49 | 78 down to 29 | Crew |
| 50 to 67 | 28 down to 11 | Neither. These records drop out. |
| 68 to 78 | 10 down to 0 | Passengers |

If everyone reports independently with equal probability, only 8.32%
of allocations pass this screen. Almost all that pass do so because
of the crew count. The observed result goes the other way.

The [Vessel Sanitation Program](https://www.cdc.gov/vessel-sanitation/cruise-ship-outbreaks/index.html)
describes a jurisdiction rule, a 3% threshold in either group and
possible exceptions. We isolate the threshold. Real illness can
cluster, and passengers and crew can differ in exposure, willingness
to report and time on board. None of the probabilities above estimates
an individual's risk of becoming infected.

## Reproduce the calculation

The [15 records](../examples/voyages/counts.csv) are the rows labelled
norovirus in the CDC table for 2024. Each group has its own denominator.
The **reported attack proportion** here is the fraction of people in
that group reporting illness over a voyage.

```@example voyages
using Pathogen, StableRNGs, DataFrames
include("docs/examples/voyages/voyages.jl")
v = VoyageReports.voyages()
passenger_higher = v.passenger_reports ./ v.passengers .> v.crew_reports ./ v.crew
(count(passenger_higher), nrow(v))
```

Passengers had the higher proportion on 14 of these 15 voyages. These
are published outbreak records. They cannot give us a rate for all
travellers. The [CDC surveillance analysis for 2006–2019](https://www.cdc.gov/mmwr/volumes/70/ss/ss7006a1.htm)
also used routine reports and divided by time spent travelling.

For our example take row 10, with a total of 78 reports. Under equal
independent reporting chances, imagine drawing 78 names from the roster
without replacement. The number of passengers among them has a
**hypergeometric distribution**.

```@example voyages
r = v[10, :]
VoyageReports.compare(r)
```

The [Julia calculation](../examples/voyages/voyages.jl) lists the possible
counts. The [R script](../examples/voyages/compare.R) uses `dhyper` in
base R. Both remove allocations that miss the threshold and divide the
remaining weights by their sum. Run the R script from the repository root.

```r
source("docs/examples/voyages/compare.R")
compare(voyages[10, ], threshold = 3, odds_ratio = 1.5)
```

```@example voyages
VoyageReports.compare(r; threshold=3, odds_ratio=1.5)
```

With a passenger-to-crew odds ratio of 1.5, the chances of a higher
passenger proportion before and after the screen are about 93.0% and
95.5%. A threshold can change a comparison in either direction.

!!! note "How the odds enter"
    Write ``x`` for the passenger count, ``m`` for the combined count,
    ``a`` and ``b`` for the two group sizes and ``\omega`` for the odds ratio.
    The independent binomial probabilities, conditional on ``m``,
    give weights proportional to

    ```math
    \binom{a}{x}\binom{b}{m-x}\omega^x.
    ```

    This is Fisher's noncentral hypergeometric distribution. Among
    selected records its normalizing sum includes only eligible values
    of ``x``. That sum depends on ``\omega``. If you estimate the odds
    ratio from selected records, the normalization matters.

## Which questions need histories?

For this count comparison we can sum over every possibility directly.
A different question gives us a reason to draw individual paths. How
many people might already have reported halfway through if each group
had a constant rate of first reports?

Neither the timing nor the identities are in the file. We construct
a fictional roster with a passenger indicator. Each person starts in
`:unreported` and has at most one `:unreported => :reported` event. There is no
transmission in this model. The rate describes reporting.

```@example voyages
process = VoyageReports.model(r; crew_probability=0.02, odds_ratio=1.5)
h = VoyageReports.history(StableRNG(721), r, process)
@assert length(h) == 78
@assert count(e -> e.individual <= r.passengers, h) == 72
@assert isfinite(loglikelihood(InferenceProblem(process), EpidemicState(h)))
(first_half=count(e -> e.time <= 0.5, h), whole_voyage=length(h))
```

One time unit is a voyage. The 2% crew probability is an assumption.
The two counts already tell us the record passed the screen, so we
need no further selection step to draw times **given those counts**
and fixed rates.

Within each group choose the required number of names uniformly.
For a reporting probability ``p`` over one voyage, the constant rate
is ``\lambda=-\log(1-p)``. Among people who report, the probability of reporting
by time ``t`` is ``(1-e^{-\lambda t})/p``. We draw times from this distribution.
There is no need to run a Markov chain. If exposure varies with contact
with others, both the allocation of names and timing can depend on
the other histories. See [conditional paths](trajectories.md).

For the source order, one inconsistent printed percentage and reuse terms,
see [data preparation](datasets.md) and the [source notice](../examples/voyages/NOTICE.txt).
