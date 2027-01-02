# When the record gives a day or a count

A register might tell us the day a patient left hospital. A paper might
give us a count of contacts with symptoms. Both are useful. They support
different questions.

The first example fits two possible outcomes when the exact times are
unknown. The second builds two fictional line lists with the same published
totals. Both exercises have an independent calculation you can use to check
a sampler.

```@contents
Pages = ["endpoints.md"]
Depth = 2
```

## Two possible outcomes after admission

In 1853, Danish records captured admissions during outbreaks in
Frederikshavn and Nykøbing. The R package
[CholeraDataDK](https://github.com/matthew-phelps/CholeraDataDK) supplies
dates and outcomes. Its preparation script excludes one disputed admission.
We use the resulting 253 records. Two lack an outcome date and cause.
We exclude them from the duration analysis, since we lack even a reliable
date at which follow-up stopped. If those two records went missing because
of the outcome, the complete records may give a biased picture.

```@example wards
include("docs/examples/admissions/outcomes.jl")
using Pathogen, Statistics, DataFrames
data = WardOutcomes.recorded_outcomes()
combine(groupby(data, :outcome), nrow => :admissions, :days => mean)
```

**Time zero** is the beginning of the recorded admission day for each
patient. We have aligned everyone by time since admission. Calendar time
and interactions between patients play no role in this exercise.
We use the day difference ``d`` between the recorded dates and place the
exit in ``(d, d+1]``. This convention accommodates same-day exits. It
approximates time since admission because the register also lacks an
admission hour. For a patient admitted halfway through the day, the
elapsed time would instead fall between ``\max(0,d-0.5)`` and
``d+0.5`` days. This matters most for short stays.

**Competing risks** describe two possible exits from the same state.
Only the first exit is observed. Let ``a`` be the discharge rate and ``b``
the death rate, both per day spent in hospital. We assume these rates
are constant across patients and throughout the stay.

```julia
course = DiseaseProcess(:admitted, :discharged, :died)
course[:admitted, :discharged] = RateFormula(:a)
course[:admitted, :died] = RateFormula(:b)
destination = Dict("discharge" => :discharged, "death" => :died)
constraints = [EventWindow(i, :admitted => destination[r.outcome], r.days, r.days+1)
               for (i,r) in enumerate(eachrow(data))]
```

An `EventWindow` requires the recorded event within bounds, so the fitted
path must contain that exit. It supplies no extra density over time.
Here it is the epidemic process itself that determines the chance of
an early or late exit within the day.

### Draw the missing hours together

Let ``r=a+b``. Given the two rates, the probability density of an exit
of type ``c`` at time ``t`` is ``\lambda_c \exp(-rt)``, with
``\lambda_c=a`` or ``b``. Conditioning on the recorded day and outcome
cancels the constant ``\lambda_c``. The fractional day has a truncated
exponential distribution. To sample it, take a uniform draw ``U`` on
the unit interval and compute

```math
t = d - \frac{\log(1 + U(\exp(-r)-1))}{r}.
```

Because patients' exits are independent given the rates, we can do
this for **every patient in one update**. The script extends
[`apply_move`](@ref) for `WithinDay`. It builds a fresh history, scores it
and returns a complete draw. The next update, `RateGibbs(:a, :b)`, uses
the exit counts and total time in hospital to redraw both rates. Each
has an independent `Gamma(1, 0.1)` prior, with shape 1 and **scale**
0.1 per day.

```julia
include("docs/examples/admissions/outcomes.jl")
using Statistics
draws = WardOutcomes.sample(; chains=4)
(mean(draws.total), mean(draws.share))
```

This block update depends on the specific model above. It would need a
new derivation if an exit changed someone else's risk, if rates changed
within a recorded day, or if reports had a separate delay. Use the more general
[date and path updates](operators.md) in those settings.

### Check the answer without simulation

```@example wards
WardOutcomes.exact_means()
```

Of 251 complete records, 153 list death as the outcome. Using midnight
on the admission day as time zero, the pooled posterior mean exit rate
is about **0.221 per day**. The model-based probability of death before
discharge is **0.609**. Both figures condition on admission and a
recorded exit in these two towns. Deaths per infection
would require an entirely different denominator.

!!! note "Why these two checks work"
    For one patient, integrating over day ``d`` gives
    ``(\lambda_c/r)\exp(-rd)(1-\exp(-r))``. Replacing the two rates with
    ``r`` and ``p=b/r`` changes the density by a factor of ``r``, the absolute
    Jacobian determinant. The equal-scale priors give an independent
    ``\mathrm{Beta}(1,1)`` prior on ``p``. There were 153 deaths, 98 discharges
    and 1,016 recorded whole days. The posterior on ``p`` is
    ``\mathrm{Beta}(154,99)``. The density for ``r`` is proportional to
    ``r\exp(-1026r)(1-\exp(-r))^{251}``.
    To compute its mean, first integrate
    ``\exp(-Ar)(1-\exp(-r))^{251}`` over positive ``r``. Substitution
    ``x=\exp(-r)`` gives the beta function ``B(A,252)``. Differentiating
    once and twice at ``A=1026`` gives the normalizer and first moment,
    using a minus sign for the first derivative. Their ratio is
    ``u+v/u`` with ``u=\sum_{k=0}^{251}(A+k)^{-1}`` and
    ``v=\sum_{k=0}^{251}(A+k)^{-2}``.

### Does the model reproduce the pattern in the records?

The two constant rates imply that the fraction of exits ending in
death should be similar for short and long stays. Yet the mean day
difference was **1.88 days for deaths and 7.43 days for discharges**.

We can check this implication without fitting any rates. Keep the 251
recorded exit days and the total of 153 deaths fixed. Under the model,
any way of assigning 153 death labels to those exits is equally likely.
Think of drawing labels from a bag without putting them back. The count
of deaths among the first 99 exits follows the **hypergeometric
distribution**, the count of one kind of label in such a draw.

```@example wards
WardOutcomes.timing_check(2)
```

The first two days account for 99 exits, including **91 deaths**.
Under the model we would expect about 60, with 53 to 68 in the
central 95% of random allocations. A sampler can agree closely with
the exact answer and still leave this discrepancy.

```@raw html
<div class="pg-lab" data-activity="ward"></div>
```

### Let the rates change after two days

Give death and discharge separate rates in each period, with the
same independent Gamma priors as above. A patient still in hospital
after two days contributes two whole days of exposure to the first
period, then time at risk and one exit in the second. For example, a
recorded stay of four days puts the final exit in ``(4,5]``. This
person contributes two days to the first period and between two and
three to the second.

```julia
draws = WardOutcomes.sample(; change=2, chains=4)
(mean(draws.total), mean(draws.share),
 mean(draws.later_total), mean(draws.later_share))
```

The change falls on a day boundary, so the same within-day sampler
works with the rates of the appropriate period. To check the estimates,
repeat the integration separately for each period. Replace 1,016 days
by 366 and 650 whole days at risk, and 251 exits by 99 and 152.

```@example wards
WardOutcomes.exact_means(; change=2)
```

| Time since admission | Mean exit rate per day | Mean probability of death given an exit |
|:--|--:|--:|
| First two days | 0.238 | 91.1% |
| From then on | 0.210 | 40.9% |

The **91.1%** refers to the outcome among those leaving hospital
in the first two days. Most of the 251 patients were still in hospital
at that point. To estimate how many admissions end in death by day two,
we also need the chance of an exit by then.

Combining the two probabilities gives the **cumulative incidence** of death by day two, the
chance that an admission has ended in death by that time, allowing for
discharge. Within a draw the chance of either exit is
``1-\exp(-2r)``. Multiply that chance by the fraction ending in
death, then average over the draws.

```julia
mean(draws.share .* (-expm1.(-2 .* draws.total)))
```

The result is about **34.5% of admissions**. Compare with the recorded
91 out of 251, or 36.3%. The same numerator, 91 observed deaths, is
also part of the comparison with 99 early exits.

**Check again.** Among people still in hospital after two days,
look at the next three days.

```@example wards
WardOutcomes.timing_check(5; start=2)
```

Of 75 exits, **48 were deaths**. The second period's constant rates
predict about 31, with a central range of 25 to 37. Even two sets of
rates miss part of the pattern. The cutoffs were chosen after looking
at the data. Each range describes a single cutoff. Trying several is an
exploratory check. Compare towns, admission practices and the precision
of the dates before interpreting a change as a biological effect.

[Julia script](../examples/admissions/outcomes.jl) · [Admissions](../examples/admissions/admissions.csv) · [Source notice](../examples/admissions/NOTICE.txt) ·
[R import and count check](../examples/admissions/compare.R) · [Attribution](datasets.md)

## Two line lists with the same published totals

[Table 2 of the Flu Watch study](https://doi.org/10.12688/wellcomeopenres.16055.1)
on seasonal coronaviruses reports
22 symptomatic, PCR-confirmed secondary case observations among 275
eligible contact observations. Twenty of 134 household outbreak episodes
had at least one such case. This **secondary attack risk** is the
proportion of eligible contacts classified as secondary cases under
the study definition. Symptom-triggered testing can miss infections.

The released contact table lacks household keys, observation end dates
and individual covariates. The separate outbreak table contains household
information. The two tables cannot support an arbitrary individual-level
linkage. What happens if we invent one?

```@example contacts
include("docs/examples/flu-watch/synthetic.jl")
using Statistics
function summarize_contacts(n)
    rows = SyntheticContacts.roster(n)
    risks = SyntheticContacts.exact(rows)
    return (total=sum(rows.recorded), risk_a=mean(risks.a), risk_b=mean(risks.b))
end
[summarize_contacts(n) for n in (17, 5)]
```

Both **synthetic** rosters have 138 contacts in group A, 137 in group B and
the same total numbers of contacts and cases as the paper. In the first,
17 recorded cases belong to A. In the second, only five do. The estimated
group difference changes sign. The study did not record these fictional
groups. No comparison between real people follows from the exercise.

We give each contact one unit of fictional follow-up. The transition
`eligible → recorded` represents meeting the case definition, with a group
rate ``\lambda``. There is no exposure from other people in this model,
and household clustering is ignored. A negative endpoint fixes an empty
path. A positive fixes the presence of one record and leaves its time
unknown. Given those constraints, a time shift and a rate draw suffice.

```julia
using Statistics
include("docs/examples/flu-watch/synthetic.jl")
rows = SyntheticContacts.roster(17)
draws = SyntheticContacts.sample(rows)
(mean(draws.a), mean(draws.b))
```

A unit exponential prior on ``\lambda`` makes the probability of a record
``p=1-\exp(-\lambda)`` uniform. With ``k`` records among ``n`` contacts the
posterior is ``\mathrm{Beta}(k+1,n-k+1)``. That is what `exact` computes.
The endpoint calculation is simpler when only a final count matters.
The graph becomes useful when duration, visits or dependence are part
of the question and suitable observations are available.

[Generate both rosters](../examples/flu-watch/synthetic.jl) ·
[What the published files contain](datasets.md) · [Model visits directly](panels.md)
