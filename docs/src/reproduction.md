# Is transmission slowing down?

An outbreak can be growing today even if recent changes have already
reduced transmission. People infected last week can still infect others.
Start by deciding which of two questions you want to answer.

| Question | What to use | What you need |
|:--|:--|:--|
| How favourable were conditions for transmission this week? | [`estimate_Rt`](@ref) | Local and imported incidence, plus a generation interval |
| How many new infections did each of last week's cases cause by today? | [`cohort_reproduction`](@ref) | Dated episodes, their transmission links and a follow-up cutoff |

**Incidence** here means the number of new infection episodes in a period.
A person who reacquires infection contributes again. The **generation
interval** is the time from one person's acquisition to their recipient's
acquisition. A **serial interval** runs from the source's symptom onset
to the recipient's. It can be negative if the recipient develops
symptoms first.

For `estimate_Rt`, supply a distribution over positive lags that
describes how infectiousness varies with time since acquisition. Recorded
transmission pairs can give a distorted picture of this timing. For
example, a study that ends early misses long intervals, and isolation
can prevent later transmissions. Report dates also include observation
delays. See [Gostic and colleagues](https://doi.org/10.1371/journal.pcbi.1008409)
for how these choices affect estimates.

```@contents
Pages = ["reproduction.md"]
Depth = 2
```

## Change conditions on day 15

Start a simulated SIR outbreak with eight people already infectious
in a population of 480. Set the mean infectious duration to five days.
On day 15, the contact rate drops from 0.42 to 0.16 per day. Allow occasional
introductions from outside. The contact rate and change point describe
the simulation. The estimator sees only the resulting infections, their
classification as local or imported, and the generation interval we choose.

The vertical dashed line marks the change we programmed. Even before
day 15, transmission can slow because fewer people remain susceptible.
Turn on **Simulated conditions** to compare the estimate with the
transmission potential in the model.

```@raw html
<div class="pg-lab" data-activity="renewal"></div>
```

Try widening the estimation window. A long window pools more cases and can
make a real change look gradual. Then change the assumed generation interval.
All curves use the **same outbreak**. The first chart uses windows ending
on the indicated day. The cohort chart groups people by when they acquired
infection. An episode can contribute children several days later.

Now end follow-up on day 20. A ring marks a cohort with at least one
active episode. In this SIR model, that person is still infectious.
Move the slider to day 20 and extend
follow-up to day 45 without moving the slider. The instantaneous estimate
for day 20 stays the same. The number of observed recipients from the
cohort can grow.

### Why can transmission slow before day 15?

Let ``S(t)`` be the number still susceptible at time ``t``. An infectious
person makes potentially infectious contacts at rate ``\beta(t)`` per
day. Contacts are equally likely to reach any of the other 479 people.
The fraction still susceptible is ``S(t)/479``. If those conditions held
over the mean five days of infectiousness, the expected number of
potentially infectious contacts with susceptible people would be

```math
R_{\mathrm{conditions}}(t) = 5 \, \beta(t) \frac{S(t)}{479}.
```

At entry this gives ``5 \times 0.42 \times 472/479 \approx 2.07``.
The purple line uses the susceptible count and contact rate at the end
of each day. At day 15 it switches to the new rate. The blue point at
day 15 still summarizes the preceding window. Wider windows can prolong
this difference. The cohort average depends on actual future contacts,
including any later changes.

This reference line holds the fraction susceptible fixed. It describes
the opportunity for onward spread. It can differ from the expected
number of **distinct people** a particular case infects. For example,
after the case infects a household member, another contact with that
person cannot cause another infection in SIR. The [household
calculation](choosing.md) shows how large this difference can be.

### Reproduce the plot

```@example growth
using Pathogen
include("docs/examples/reproduction/change.jl")
sim, entry = ChangingContacts.outbreak()
counts = episode_incidence(sim, 0:45)
(sum(counts.local_cases), sum(counts.imported))
```

```@example growth
conditions = ChangingContacts.conditions(sim)
conditions[[1,15,16,17], :]
```

```@example growth
instant = estimate_Rt(sim, 0:45, Exponential(5.0);
    window=7, prehistory=entry, prior=Gamma(2.0, 0.5))
instant[[1,16], [:left, :right, :local_cases, :imported, :Rt, :lower, :upper]]
```

**Instantaneous reproduction** ``R_t`` describes the expected number of
secondary infections per primary infection if conditions in a given period
were to continue over its infectious lifetime. The calculation uses a
**renewal model**. Earlier infections generate pressure for new infections
according to the assumed generation interval. When ``R_t=1``, local
incidence matches this pressure in expectation. Introductions can keep
total incidence high even when local transmission is below replacement.

Here `entry` supplies eight zeros. We know from the simulation design
that all eight infections were present at day zero and assign their
acquisitions to that day. In field data the ages of prevalent infections
may be unknown. Document and vary any assumptions about those dates.
A missing observation is different from a day with zero cases.

```@example growth
cohorts = cohort_reproduction(sim, 0:5:45; cutoff=45)
cohorts[:, [:left, :right, :episodes, :offspring, :active_at_cutoff, :realized_R]]
```

A **cohort** groups episodes acquired during the same interval. Each
episode contributes the number of acquisitions directly linked to it by
the cutoff, including zero. Two transmissions to the same person count
twice. An entry episode can be a parent but has no dated
acquisition in the history and stays outside the cohort denominator.
A missing `realized_R` means the cohort was empty.

`active_at_cutoff` counts episodes that have started and have yet to
end. The [disease graph](histories.md) defines which states belong to
an episode. In an SEIR model, someone who is exposed but not yet
infectious has an active episode. For example, a person exposed on day
1 who becomes infectious on day 3 adds one to this count on day 2.

Recent cohorts often have less opportunity to transmit before follow-up
ends. This is **right censoring** of future offspring, which this summary
leaves unadjusted.

```@example growth
early = cohort_reproduction(sim, 0:5:20; cutoff=20)
later = cohort_reproduction(sim, 0:5:20; cutoff=45)
[early[end, :offspring], later[end, :offspring]]
```

For the simulated records used here, **18 people** acquired infection
after day 15 through day 20. By day 20 we could count **one** person
they infected. Nine of the 18 were still infectious. By day 45 we
could count **ten** recipients. The mean went from 1/18 to 10/18
because we allowed longer to observe transmissions.

For your own study, check the cohort size and the number of active
episodes alongside each cohort average. With uncertain histories,
repeat that check across the fitted draws.

The cohort measure and the instantaneous estimate can turn at different
dates. See [Fraser (2007)](https://doi.org/10.1371/journal.pone.0000758)
for the distinction. The **basic reproduction number** ``R_0`` asks about
introduction into a fully susceptible population under specified baseline
conditions. Neither chart directly estimates that quantity.

To draw both series in Julia, use the [example plotting functions](../examples/reproduction/curves.jl).
They leave a gap when a window has no estimate. The [worked figure](plotting.md)
shows how to interpret the markers.

```julia
using Plots
include("docs/examples/reproduction/curves.jl")
a = ReproductionFigures.instantaneous(instant; xlabel="Window end (day)")
b = ReproductionFigures.cohorts(cohorts; xlabel="Cohort end (day)")
plot(a, b; layout=(2,1), size=(740,540))
```

[Download the Julia example](../examples/reproduction/change.jl)

## If all you have are counts

Suppose you have ten daily counts and know which are introductions. In
this example, 60%, 30% and 10% of transmission pressure fall one, two and
three days after acquisition. No earlier days were recorded.

```@example counts
using Pathogen
cases = [0,18,25,22,21,15,12,9,7,5]
imports = [10,1,2,0,1,0,0,0,0,0]
rt = estimate_Rt(cases, [0.6,0.3,0.1]; imported=imports,
                 window=3, prior=Gamma(4.0,0.5))
rt[:, [:left, :right, :status, :Rt, :lower, :upper]]
```

The first estimate with complete data covers days 4 through 6, written
`(3,6]`. The posterior mean is approximately **0.878** and the equal-tail
95% interval runs from **0.673 to 1.110**. Under the stated model, the
posterior assigns 2.5% probability below and 2.5% above these limits.
Adjacent windows share two days of data, so their estimates are dependent.

In [EpiEstim](https://mrc-ide.github.io/EpiEstim/reference/estimate_R.html),
set `si_distr=c(0,0.6,0.3,0.1)`. Its first entry corresponds to lag zero.
In Pathogen the first entry of the lag vector corresponds to **lag one**.
EpiEstim specifies the prior mean and standard deviation. For mean 2
and standard deviation 1, use `Gamma(4.0,0.5)` in Julia, where the
second argument is the scale. All five complete windows match EpiEstim
2.2-5 for the posterior mean, standard deviation and interval limits to
within ``10^{-9}``. [Run the R comparison](../examples/reproduction/compare.R).

### What changes with exact dates?

With counted days, the method assumes earlier bins supply the pressure.
With a dated `History` and a continuous generation interval distribution,
the method integrates pressure at the actual times. An acquisition this
morning can contribute to another this afternoon. The displayed bins
select reporting windows. They do not round the simulated events.
When the original dates are rounded and tied, use the count calculation
or model uncertainty in the dates.

!!! note "Where the estimate comes from"
    Let ``L_t`` and ``M_t`` be local and imported counts. With positive-lag
    weights ``w_s`` summing to one, infectious pressure on day ``t`` is
    ``\Lambda_t=\sum_{s\ge1} w_s (L_{t-s}+M_{t-s})``. We model local
    incidence as Poisson with mean ``R\Lambda_t``, holding ``R`` constant
    within one window. This follows the [Cori et al. approach](https://doi.org/10.1093/aje/kwt133)
    with [imports as described by Thompson et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7105007/).

    If ``K`` is the total local count and ``A=\sum_t\Lambda_t``,
    the part of the likelihood involving ``R`` is proportional to
    ``R^K\exp(-RA)``. A prior with shape ``a`` and scale ``b`` gives a
    Gamma posterior with shape ``a+K`` and scale ``1/(1/b+A)``.
    The maximum likelihood estimate, when identified, is ``K/A``.

    For continuous dates the conditional event intensity at time ``t``
    is ``R\sum_{u<t}g(t-u)``. Here ``u`` ranges over earlier acquisition
    dates, including imports, and ``g`` is the generation interval density.
    Over ``(l,r]`` the pressure is
    ``A=\sum_{u<r}[F(r-u)-F(\max(0,l-u))]``
    with ``F`` the cumulative probability under ``g``.
    The same Gamma calculation follows. Each local infection needs positive
    pressure at its own date, even if total pressure over the window is
    positive. When a lag equals the shortest possible generation interval,
    its contribution is zero. At interior jumps in a density the supplied
    density value decides support. With rounded dates, prefer counts or
    fit uncertain acquisition dates.

## What happens if we ignore introductions?

A health department receives 962 notifications in one week. Only 257
are classified as locally acquired. Which number should appear in the
numerator when estimating local transmission? Should earlier imported
cases enter the denominator?

These are real counts for New South Wales, Australia, in the week ending
25 March 2020. We call overseas and interstate cases **imports** relative
to this boundary. Try three ways of handling the same notifications.

```@raw html
<div class="pg-lab" data-activity="notifications"></div>
```

!!! warning "An example of sensitivity to assumptions"
    The date here is the date of notification. Infection may have occurred
    many days earlier. The dates of arrival, isolation and contacts are
    unknown. We use invented weights with mean lag five days. These curves
    show the consequences of the calculation. They cannot establish when
    transmission in New South Wales crossed the threshold of one.

```@example nsw
using Pathogen
include("docs/examples/notifications/counts.jl")
curves = Notifications.scenarios()
for (rule, result) in pairs(curves)
    row = only(eachrow(result[result.date .== "2020-03-25", :]))
    println((rule=rule, cases=Int(row.local_cases), pressure=row.pressure, estimate=row.Rt))
end
@assert isapprox(curves.separate.Rt[2], 261/382.12) # hide
@assert isapprox(curves.combined.Rt[2], 966/382.12) # hide
@assert isapprox(curves.excluded.Rt[2], 261/137.04) # hide
```

All three calculations use a seven-day window, the same Gamma prior
as above and lag weights proportional to 1, 2, 3, 4, 5, 4, 3, 2, 1.
A seven-day window needs **nine earlier days** for these weights.
The source omits dates before 9 March. The first complete window
therefore ends on 24 March.

- **Separate.** Count only the 257 local cases in the numerator.
  Let earlier imports generate the same pressure as earlier local cases.
  The posterior mean is ``(257+4)/(380.12+2)`` or **0.68**.
- **Combine.** Call all 962 notifications local. The pressure stays the
  same and the mean rises to **2.53**.
- **Exclude.** Retain the 257 local cases but remove all imported cases
  from earlier pressure. This assumes no opportunity for onward spread
  from imports. Pressure falls to 135.04 and the mean rises to **1.90**.

A narrow interval in any one calculation cannot settle which assumption
is credible. Check how a case was classified and when someone became
able to expose the local population. Use [individual histories](histories.md)
when those times matter and records can inform them.

[Julia example](../examples/notifications/counts.jl) ·
[Run in EpiEstim](../examples/notifications/compare.R) ·
[Counts and credit](datasets.md) · [Source notice](../examples/notifications/NOTICE.txt)

## If dates and parents are uncertain

### A date and a source we can check by hand

A acquired infection from outside on day 1 and stayed infectious through
day 3. B has a perfect positive test on day 3. In this SIR example, B
first comes into contact with A and the outside community on day 1.
From then on each contributes a rate of 0.5 per day. Recovery occurs at
rate 1 per day.

What do we know about B? Exactly one acquisition occurred after day 1.
B cannot have recovered before the test. If the acquisition time was
``u``, the probability of avoiding infection until then is
``\exp[-(u-1)]``. The total infection rate there is 1. The probability
of remaining infectious until the test is ``\exp[-(3-u)]``. Multiply
these terms to get ``\exp(-2)`` for every allowed date. B's acquisition
time is **uniform between days 1 and 3** and each source has probability
one half.

```@example uncertain
using Pathogen
include("docs/examples/reproduction/uncertain.jl")
fit = UncertainDates.fit_dates()
rt, cohorts = UncertainDates.summaries(fit)
cohorts[:, [:left, :right, :nonempty, :realized_R]]
```

The [script](../examples/reproduction/uncertain.jl) starts four chains
with different dates. A's path stays fixed. `EventTimeGibbs()` draws B's
date and `ResampleSources()` draws the parent. We can use these two
moves alone because the test and the disease course fix the number of
events. With an imperfect test we would need an update that can also
change the event count.

- A is always in the first cohort and has one direct recipient in
  about half of the draws. Expect `realized_R` near 0.5.
- B is in either the second or the third cohort. Each is nonempty
  about half the time. B cannot infect anyone else in this roster.
  The mean number of direct recipients is exactly zero whenever B's
  cohort is present.

```@example uncertain
rt[2:2, [:left, :right, :local_cases, :imported, :Rt, :lower, :upper]]
```

For the two-day window ending on day 3, the renewal estimate is near
**0.623**. This answers a different question. Each fitted history gives
a possible amount of transmission pressure and a classification of B
as local or imported. We then use an exponential generation interval
with mean one day and a Gamma prior with shape and scale both equal to one.

!!! tip "Integrate over the two sources and all possible dates"
    With this generation interval, the pressure between days 1 and 3 is
    ``(1-e^{-2})+(1-e^{-(3-u)})``. A contributes the first term.
    B contributes the second, regardless of who infected B.

    Let ``z`` be 1 when A infected B and 0 otherwise. The posterior
    mean given the date and source is
    ``(1+z)/(3-e^{-2}-e^{-(3-u)})``. Average the numerator over the
    two possible sources to get 1.5. Then integrate the resulting ratio
    over the uniform date. Writing ``b=3-e^{-2}``, we obtain
    ``(0.75/b)\log[(b e^2-1)/(b-1)]``. This is the value returned by
    `UncertainDates.exact_mean()`. The date belongs inside the ratio.

This is an arithmetic check in a tiny roster. The wide interval reflects
how little one uncertain event tells us about population transmission.

### Apply the same calculation to your own fit

Use a fitted model to carry that uncertainty forward. With a retained
transmission network, each draw already includes its own links. A
conventional ILM with source-specific rates draws a compatible set of
links for each retained history when needed.

```julia
using StableRNGs
# This example assumes a fit over days 0 to 45 with no entry infections.
rt = estimate_Rt(StableRNG(37), fit, 0:45, Exponential(5.0);
                 burnin=501, window=7)
realized = cohort_reproduction(StableRNG(37), fit, 0:5:45;
                               burnin=501, cutoff=45)
```

`estimate_Rt` returns a **mixture**. Each retained history contributes one
Gamma distribution. The mean averages the individual means. The interval
comes from quantiles of the combined distribution. With `by_draw=true`,
inspect separate rows for each chain and saved sweep. This two-stage
summary applies a new renewal model to the histories. It does not change
the original fit or automatically correct for observation bias. For
`cohort_reproduction`, `nonempty` gives the probability the cohort occurs
and `realized_R` is conditional on a nonempty cohort. Its interval
uses the retained offspring ratios, trimming up to 2.5% from each end
at the default 95% level. If only two draws contain an episode and
their ratios are 0 and 2, the interval is 0 to 2. Check how many
draws actually informed it.

### Why combine distributions before taking an interval?

Suppose two sets of possible histories have equal weight. Both give
an infectious pressure of 0.8 for the day. In one set there are no local
acquisitions that day. In the other there are nine. With the default
Gamma prior, the two updated distributions have shapes 1 and 10 and
a common scale of 1.

The combined 95% interval runs from about **0.05 to 15.71**. Averaging
the individual lower limits and the individual upper limits would give
2.41 to 10.39. That narrower interval covers only **34%** of the combined
distribution. It excludes many of the possibilities supported by each
history.

```@example mixture
using Pathogen
a, b = Gamma(1.0,1.0), Gamma(10.0,1.0)
average_limit(p) = (quantile(a,p) + quantile(b,p))/2
probability_below(x) = (cdf(a,x) + cdf(b,x))/2
lo, hi = average_limit(0.025), average_limit(0.975)
@assert isapprox(probability_below(0.0513), 0.025; atol=1e-5) # hide
@assert isapprox(probability_below(15.7052), 0.975; atol=1e-5) # hide
(average_limits=(lo,hi), coverage=probability_below(hi)-probability_below(lo))
```

### Checks before interpreting a curve

- **Outside pressure.** `external=:imported` assumes an external parent
  represents a geographic introduction. It may instead represent a missing
  local source. Use `external=:local` only with a reason to count every
  acquisition as local. A total-only risk cannot label introductions.
  The model treats imports as contributing pressure from acquisition.
  Arrival after infection can require a different calculation.
- **Coverage.** A one-pass case series needs `assume_complete=true` for
  the requested dates. A list of notifications rarely establishes complete
  coverage by itself. Reports can lag infections, especially near the end.
  A fixed history always limits the bins and cutoff to its own follow-up.
- **History.** For the lag calculation `prehistory` supplies earlier total
  counts in chronological order. If you omit those counts in a dated
  history, Pathogen uses any complete earlier bins inside its follow-up.
  For the continuous calculation it gives
  acquisition times at or before process entry. Unlisted earlier acquisitions
  are assumed absent in the continuous calculation. A one-pass history
  with no dated events has no time origin. With `assume_complete=true`
  the first requested edge is treated as entry in that case.
- **Flags.** `:incomplete` marks a missing lag history. `:prior_only` means
  there was neither pressure nor a local event. `:incompatible` marks a local
  event without possible prior pressure. `:underflow` flags pressure too small
  for the calculation to represent. Undefined estimates stay missing.
  A mixture containing an incompatible draw also stays undefined.
- **Assumptions.** Vary the interval distribution, window width and prior.
  A change in testing, local contact patterns or the age distribution of
  introductions can change the curve. The interval describes uncertainty
  under the assumptions supplied to the estimator.
