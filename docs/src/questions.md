# Epidemiological questions

Use the same questions when planning a fit, inspecting traces, and reporting
posterior estimates. You can also ask new questions of saved histories.

```julia
questions = [
    EverInfected(12),
    InfectiousAt(12, 30.0),
    InfectionDate(12),
    Before(12, 17),
    InfectedBy(17, 12),
    IntroductionCount(),
    ReproductionNumber(to=30.0),
]

plan = sampling_plan(fit, questions...)
rows = question_draws(fit, plan)
estimates = posterior_estimates(fit, questions)
```

`EverInfected` refers to acquisition during follow-up. Someone infectious
at entry can have zero follow-up acquisitions. `EpisodeCount` includes
reacquisitions, and `InfectionDate(i; episode=2)` identifies the second
follow-up acquisition by chronological order. `Before(i, j)` tests strict
ordering of the requested acquisitions, so a tie yields zero. `ClockRate`
and `ParameterValue` read estimated parameters by name.

`InfectedBy(recipient, source)` conditions on a recipient acquisition.
A source of `0` means outside the roster. `IntroductionCount` counts all
follow-up acquisitions with that attribution. Use
`TransmissionRoute((12, 0), 17, (12, 1))` to ask whether person 12's entry
episode infected person 17's first follow-up episode, which then infected
person 12's first follow-up episode. The estimate checks both links within
the same history and conditions on all three episodes existing. Set
`introduced=true` when the first episode was acquired during follow-up and
the route also requires its source to be outside the roster. When a
one-pass fit permits tied dates, a link can follow the recorded event
order even though `Before` returns zero for that pair.

`ReproductionNumber(from=10.0, to=30.0, cutoff=45.0)` averages realized
direct child acquisitions through day 45 across all episodes acquired in
`(10, 30]`. The denominator includes episodes with zero children. The
posterior estimate averages these per-history ratios among nonempty
cohorts. The cutoff can truncate offspring from episodes still active
then. For a one-pass fit the answer describes only events included in
the fitted case series. [`cohort_reproduction`](@ref) summarizes dated
cohorts with their sizes, remaining active episodes and intervals.
[`estimate_Rt`](@ref) fits an instantaneous renewal-model quantity.

Questions about sources require decomposed rates. By default a decomposed
ILM integrates over source assignments within each saved history. A
retained network supplies one coherent set of links for route,
introduction and reproduction questions. A PhyloILM can average a single
`InfectedBy` answer over its conditional parents given the other retained
links. Sequence evidence can couple those links, so multiplying such
probabilities across recipients does not give the probability of a route.
Source averaging in the summary leaves the fitted distribution of the
histories unchanged.

## Read uncertainty and precision

`occurrence` is the posterior fraction or weight for which a question is
defined. `estimate` averages over those states.

| Question | When an answer is defined |
|:--|:--|
| Acquisition date or `InfectedBy` | The specified follow-up acquisition took place |
| `Before` or `TransmissionRoute` | Every requested episode exists |
| `ReproductionNumber` | The acquisition cohort contains at least one episode |
| Status, episode count, introduction count or parameter | Every supported draw |

Report `occurrence` alongside the estimate for conditional questions. For
`InfectedBy` and `TransmissionRoute`, a defined answer can be zero. The
product of `occurrence` and a defined `estimate` gives the posterior
probability that the required episodes and the proposed transmission
both occurred. Zero conditioning mass gives zero joint probability.

`question_draws(tempered)` and `posterior_estimates(tempered)` use the stored
plan on the cold chains. Use `chain`, `sweep` and `index` to inspect traces
for each question, including changes in episode presence. For Monte Carlo
errors on conditional means, keep the original sweeps and track both
the presence indicator and the answer times the presence indicator. The
conditional estimate is the ratio of their means. A constant trace needs
interpretation alongside other chains and what the evidence fixes.

For `ParticleFit`, the same functions use the stored plan and posterior
weights. Filter to one question by `index` before summing `weight` or plotting
a weighted distribution. `ancestor` identifies the initial proposal for
each lineage. Compare independently seeded fits as well as the effective
number of particles and lineages in each conditioning event. These weight
diagnostics measure concentration. They do not measure MCMC autocorrelation
or Monte Carlo error across independent runs.

### Diagnose the questions you plan to report

The [example helper](../examples/plans/question_diagnostics.jl) uses the
[documentation environment](examples.md). Pass production sampling time
when comparing efficiency, and time initialization and warmup separately.
Warm up the code before timing so compilation has less influence.

```julia
include("docs/examples/plans/question_diagnostics.jl")
import .QuestionDiagnostics as QD

extraction = @timed question_draws(fit, plan; burnin=101)
report = QD.chain_precision(extraction.value; seconds=production_seconds + extraction.time)
display(report.summary)
display(report.by_chain)
QD.question_trace(extraction.value, 3)  # third question, the acquisition date
```

Use `burnin=101` when each chain saved initialization and the first 100
warmup sweeps. Check actual saved sweeps if recording was less frequent.
The helper reports rank-normalized split R̂, bulk ESS, tail ESS for
fully defined nonbinary quantities, and MCSE for each mean where these
are defined. For a conditional mean, its R̂, bulk ESS and MCSE describe
the ratio's influence series. The occurrence indicator has its own
diagnostics. In `by_chain`, presence changes count defined-to-missing and
missing-to-defined transitions. Value changes count differences between
adjacent defined answers. Missing values appear as gaps in the answer trace.

The example sets aside MCSE when there are fewer than ten defined draws
in any chain, or when either outcome of a binary quantity appears fewer
than ten times in a chain. This count is a screen for sparse traces.
Compare the results across chains and judge the MCSE against precision
in the units you plan to report. With tiny occurrence probabilities, you
may be able to report how rarely the conditioning event appeared before
you have enough information about what happens given occurrence.

For particles, use independently seeded fits to the same problem with
comparable budgets. Compare the between-fit spread with the within-fit
weight and ancestry diagnostics.

```julia
comparison = QD.particle_precision(independent_fits, questions; seconds=production_times)
display(comparison.by_fit)
display(comparison.summary)
```

`by_fit` shows how much mass each fit assigns to the conditioning event,
including `log_occurrence` for very rare events. The pooled estimate gives
each fit equal total weight before conditioning, so its conditional
estimate contributes in proportion to that fit's occurrence. A fit with
zero occurrence contributes zero to both the numerator and denominator.
`pooled_mcse` uses the independent fits' influence on this ratio and is
unavailable with fewer than two contributing fits. Compare it with the
per-fit results. `log_mean_occurrence` and `relative_occurrence_mcse`
keep their scale even when the pooled occurrence rounds to zero.

Run the small check from the repository root.

```sh
julia --project=docs docs/examples/plans/check_question_diagnostics.jl
```

### Add a custom question

Add a question by providing any deterministic calculation of one saved draw.
Keep the draw read-only and return `missing` for an undefined answer.

```julia
total_acquisitions = InferenceQuestion("total acquisitions", draw ->
    count(_ -> true, acquisitions(draw.history)))
posterior_estimates(fit, total_acquisitions)
```

```@docs
EverInfected
InfectiousAt
EpisodeCount
InfectionDate
Before
InfectedBy
IntroductionCount
TransmissionRoute
ReproductionNumber
ParameterValue
ClockRate
```
