# Epidemiological questions

Use the same questions when planning a fit, inspecting traces and reporting
posterior estimates. You can also ask new questions of saved histories.
Choose the unit first. A person can contribute several episodes, and
one episode can lead to several transmissions.

| What do you want to know? | Ask Pathogen |
|:--|:--|
| Did A acquire infection by day 5? Were they infectious **on** day 5? | `EverInfected(a; time=5)` and `InfectiousAt(a, 5)` |
| How many infections did A acquire? When was the second? | `EpisodeCount(a)` and `InfectionDate(a; episode=2)` |
| Did A acquire before B? Did A infect B? | `Before(a, b)` and `InfectedBy(b, a)` |
| Did B acquire from outside? How many introductions were there in total? | `InfectedBy(b, 0)` and `IntroductionCount()` |
| Could an untested person B have linked A to C? | `TransmissionRoute(a, b, c)` with B on the roster |
| How many direct infections did each episode in a cohort cause on average? | `ReproductionNumber(from=10, to=20, cutoff=30)` |
| How did transmission potential change over time? | [`estimate_Rt`](reproduction.md) with incidence and an assumed generation interval |
| What are the contact rate and molecular clock rate? | `ParameterValue(:contact)` and `ClockRate(:clock)` when estimated under those names |

Here `a`, `b` and `c` are roster indices. For example, suppose `fit`
has draws for at least 17 people, provides rates by source and covers day 30.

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
estimates = posterior_estimates(fit, plan)
```

`EverInfected` refers to acquisition during follow-up. Someone infectious
at entry can have zero follow-up acquisitions. `EpisodeCount` includes
reacquisitions, and `InfectionDate(i; episode=2)` identifies the second
follow-up acquisition by chronological order. `Before(i, j)` tests strict
ordering of the requested acquisitions, so a tie yields zero. `ClockRate`
and `ParameterValue` read estimated parameters by name.

Questions count acquisitions in time order within each history. In the
[shared room example](histories.md#Record-a-particular-history), person 1
acquires infection twice, at events 11 and 14. Use `InfectionDate(1; episode=2)`
to ask about the second acquisition across draws. Use `EpisodeID(1, 14)`
to identify that episode when inspecting links in this particular history.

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

### What is the distribution of the answer?

Use `posterior_estimates` for a mean or probability and `question_draws`
for the underlying rows. Check the `estimator` column before plotting.
For example, a negative test gives a probability of 5/17 in the
[one-person example](start.md). A histogram of the conditional answers
has a single spike at 5/17. The infection indicator itself takes values
zero and one. Use `EverInfected(1; estimator=:draw)` to see those values.
Likewise, a distribution of expected introduction counts can have a
different spread from the distribution of realized counts. The latter
needs a network for each history.

For a question without a named constructor, give `InferenceQuestion`
a deterministic function returning a number or `missing`. In an SIS
model, these questions give the distribution of infectious prevalence
on day 5 and the probability that at least two people were infectious.
They require a follow-up window that covers day 5.

```julia
infectious_count(d) = state_counts(d.history, 5.0)[:I]
counts = InferenceQuestion("Infectious on day 5", infectious_count)
two_or_more = InferenceQuestion("At least two", d -> infectious_count(d) >= 2)
rows = question_draws(fit, counts)
posterior_estimates(fit, two_or_more)
```

For ordinary chains, each retained row contributes equally. For
particles, weight each value by its `weight` and normalize within
the defined answers. A custom question reads one realized draw. If it
depends on multiple links, use a fit with retained transmission links.

### Which histories count?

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

Use `question_draws(tempered, questions)` to read only the cold chains of a
tempered fit and `posterior_estimates(particles, questions)` for a particle
fit. You can omit the question argument when the run's stored plan includes
questions. Pass the questions explicitly for a plan created without them.

Chain rows retain `chain`, `sweep` and the question's `index`. For Monte
Carlo errors on conditional means, keep the original sweeps and track
both the presence indicator and the answer times that indicator. The
conditional estimate is the ratio of their means. Consider what the
evidence fixes when interpreting a constant trace.

Particle rows retain posterior weights, and `ancestor` identifies the
initial proposal for each lineage. Select a question by `index` before
summing weights or plotting a weighted distribution. Effective particles
and lineages measure weight concentration within the conditioning event.
Use independent runs to assess Monte Carlo error.

### Diagnose the questions you plan to report

The [example helper](../examples/plans/question_diagnostics.jl) uses the
[documentation environment](examples.md). In this small example person 1
tested negative at the end of follow-up, and person 2 was infectious at
entry. Person 1's acquisition date has a defined answer only in histories
with an acquisition. These short runs illustrate the plots.

```@example questionplots
using Pathogen, StableRNGs
include("docs/examples/plans/question_diagnostics.jl")
import .QuestionDiagnostics as QD

t = log(4.0)
model = EpidemicModel(PhyloILM, DiseaseGraph(:SIS), Population(DataFrame(id=1:2)),
    [:S, :I], (0.0, t), (acquire=SourceRates(0.5, zeros(2, 2)), recover=[0.5, 0.0]);
    genetics=GeneticData(JC69(0.1)))
visits = VisitSchedule([(1, t)]; sensitivity=0.8, specificity=0.9)
samples = [SequenceSample(1, 2, t, DNASeq("A"))]
demo = MCMC(model, visits, [false]; samples)
demo_questions = (EverInfected(1; estimator=:draw), InfectionDate(1))
demo_plan = sampling_plan(demo, demo_questions...)
rng = StableRNG(541)
start!(rng, demo, 2)
iterate!(rng, demo, 12, demo_plan; save_every=0)
iterate!(rng, demo, 40, demo_plan; save_every=2)
rows = question_draws(demo, demo_plan)
QD.question_trace(rows, 2)
```

Each point marks a defined date, even when the dates on either side are
missing. The line breaks at each gap. In the lower panel, each chain has
its own row within the **Defined** and **Undefined** categories. Read the
two panels at the same saved sweep to see which dates were sampled.

`chain_precision` reports
rank-normalized split R̂, bulk ESS, tail ESS for fully defined nonbinary
quantities, and MCSE where these are defined. For a conditional mean, its
diagnostics use the ratio's influence series. The occurrence indicator has
its own diagnostics and `by_chain` counts changes in presence and changes
between adjacent defined answers.

The helper withholds ESS and MCSE when any chain has fewer than ten
defined draws, or when either outcome of a binary quantity occurs fewer
than ten times in any chain. R̂ can still reveal disagreement. Chains
that each stay fixed at different values are marked `:stalled`. Compare
the chains and judge the MCSE in the units you plan to report.

`chain_precision` needs the same regularly spaced saved sweeps in every
chain. Check the actual sweep numbers after an interruption or a change to
`save_every`. You can select a regular range that every chain saved,
including undefined rows. In the example, the default `burnin=1` skips
initialization and the warmup saved no draws. If you saved initialization
and all 100 warmup sweeps in another fit, use `burnin=101`.

```@example questionplots
report = QD.chain_precision(rows; sweeps=20:2:52)
report.by_chain
```

To compare efficiency, pass the measured sampling time plus the time to
extract the answers as `seconds`. Time initialization and warmup separately.
Use elapsed time for the portion being compared when selecting a sweep range.

For a particle fit, plot the cumulative distribution of the defined answers
using their normalized posterior weights. The plot labels the mass excluded
because the question is undefined. Each step adds the conditional weight
of the particles with that answer.

```@example questionplots
particles = annealed_smc(StableRNG(542), demo, demo_plan;
    particles=48, sweeps=0, resample_threshold=0.0)
particle_rows = question_draws(particles, demo_questions)
QD.particle_distribution(particle_rows, 2)
```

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

Run the helper's checks from the repository root.

```sh
GKSwstype=100 julia --project=docs docs/examples/plans/check_question_diagnostics.jl
```

### How many people did surveillance miss?

In the [four-person study](choosing.md#Ask-the-planner), A and D tested
negative at every visit. B and C had no visits. How many of the two
tested people acquired infection during follow-up? Count a person with
two episodes only once. Compute the total **within each draw** to preserve
dependence between people.

For each count, turn the answer into a zero or one. Its mean estimates
the probability of that count. Use the [diagnostics helper](../examples/plans/question_diagnostics.jl)
on each indicator to check agreement across chains and estimate the
Monte Carlo standard error (MCSE) in probability units.

```@example missed
using Pathogen, StableRNGs
include("docs/examples/plans/questions.jl")
include("docs/examples/plans/question_diagnostics.jl")
import .QuestionDiagnostics as QD

study = Plans.fit(:network, :visits)
fit = infer(StableRNG(543), study; chains=4, warmup=200, sweeps=10_000)
no_positive = (1, 4)
missed = InferenceQuestion("People missed", d ->
    length(Set(e.individual for e in acquisitions(d.history)
               if e.individual in no_positive)))
rows = question_draws(fit, missed)
@assert all(x -> x in 0:2, rows.value) # hide
probabilities = map(0:2) do n
    indicator = copy(rows)
    indicator.value .= rows.value .== n
    s = QD.chain_precision(indicator).summary[1, :]
    (people=n, probability=s.estimate, mcse=s.mcse, rhat=s.rhat)
end
DataFrame(probabilities)
```

Adding the two individual probabilities gives the expected count.
Multiplying them would put the chance of both acquiring infection at
only 15.2%. They can infect each other and share exposure to the rest
of the household. Counting within histories preserves that dependence.
For a particle fit, sum the weights for each count instead of counting rows.

**Check the simulation.** Numerical integration gives 46.1% for neither,
29.6% for exactly one and 24.2% for both. To reproduce the calculation,
adapt the [household transition matrix](panels.md#Compare-the-same-model-two-ways).
Use three states for each tested person (never infected, infectious,
susceptible again) and two for each untested person.
Propagate the 36 probabilities to each
visit, weighting a negative result by 0.10 if infectious and 0.95 otherwise.
Continue to day 12. Integrate the unnormalized masses over the two
independent Gamma priors in [the model](../examples/plans/questions.jl)
before dividing by their sum. Compare each discrepancy with its MCSE.
If it persists across longer runs, check the study assumptions, the
calculation and how well the chains explore different histories.

If you compare schedules with `tune_sampler`, a custom question with an
answer on every pilot draw leaves the ranking inconclusive. The planner
cannot tell whether the function could return `missing` on another history.
Compare schedules on related built-in questions, then check precision for
the count itself.

See the [question constructors and their arguments](results-api.md#Questions-about-an-outbreak)
for the full list, or [extend the model](extensions.md) to combine a custom question with your own surveillance rules.
