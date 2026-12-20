# From a question to an estimate

A person tests negative at two visits. A second person is known to have
acquired infection between them. Was the first person ever infected?
Could they have been the source of the second person's infection?

The following example uses a susceptible–infectious–susceptible (SIS)
model. Each person can acquire infection again after recovery. An infected
person is immediately infectious. A rate is a chance per unit of time
in the limit of a short interval. Rates can be greater than one.

## Ask about infection and transmission

```julia
using Pathogen, Random
rng = MersenneTwister(723)
T = log(4.0)
pop = Population(DataFrame(id=1:2))
g = DiseaseGraph(:SIS)
pair = [0.0 1.0; 1.0 0.0]
rates = (acquire=SourceRates(0.5, pair), recover=0.5)
m = EpidemicModel(ILM, g, pop, [:S, :S], (0.0, T), rates)
visits = VisitSchedule([(1, T/3), (1, 2T/3), (1, T)];
                       sensitivity=0.8, specificity=0.9, missed=[false, true, false])
fit = MCMC(m, visits, [false, missing, false]; hidden=[1])

u = 0.6762752085397787
for times in ((), (0.2,), (0.2, 0.7), (0.2, 0.7, 1.1))
    events = [Event(1, 2, :acquire, u)]
    for (k, t) in enumerate(times)
        push!(events, Event(k+1, 1, isodd(k) ? :acquire : :recover, t))
    end
    start!(rng, fit; history=History(g, m.initial, m.window, events))
end

questions = (InferenceQuestion(:ever, 1), InferenceQuestion(:infectious, 1),
             InferenceQuestion(:source, 2, 1), InferenceQuestion(:date, 1))
plan = sampling_plan(fit, questions...)
display(plan)
iterate!(fit, 1000, plan)
display(posterior_estimates(fit, plan; burnin=201))
display(move_diagnostics(fit))
```

The missed visit is ignorable in this example. Sensitivity is the
probability of a positive result while infectious. Specificity is the
probability of a negative result while susceptible. Both rates and test
properties are fixed. Person 2's supplied path stays fixed. The four
starting histories disagree about person 1, whose path can change.

The first two estimates should be close to 0.5231 and 0.2796. In this
small example `conditional_status(fit, 1)` integrates the only unknown
path. It includes the second person's waiting time and acquisition.
Since everything else is fixed, each draw gives the same integrated
answer. The first or second test alone would give a different answer.
With more hidden people, a different set of paths is held fixed at
each draw and the integrated estimates can vary.

The third question asks if person 1 infected person 2. Estimates for this
example should approach 0.1355. The fourth gives the mean first acquisition
date among histories with at least one acquisition by person 1. Read
`occurrence` beside the date. `question_draws(fit, plan)` keeps missing
dates on the original sweep numbers. Use `estimator=:draw` to inspect
sampled indicators, where available. Use full histories and matched
parents for questions about transmission chains.

## Compare schedules before a longer run

```julia
pilot = tune_sampler(rng, fit, questions...; warmup=40, sweeps=160)
display(pilot.comparisons)
display(pilot.moves)
display(pilot.skipped)
display(pilot.plan)
```

A pilot is a short preliminary run. Each candidate starts on private
copies of your chains. The pilot tests complete sweeps and estimates
Monte Carlo error, the variation caused by finite sampling time.
It compares the largest scaled error across the questions, accounting for
computation time. It can use a sampled indicator for one question and
a conditional probability for another. A constant trace may reflect a
known value, a rare event or a stuck chain. Check `ranked` and inspect the
traces. An unranked plan is a starting suggestion.

A short run can contain an episode on every sweep even when an empty
path has positive probability. For a date, source or order, check the
`occurrence` and `occurrence_mcse` columns. If every draw supplies an
answer and the model information does not establish that the required
episodes must occur, the pilot leaves the occurrence error missing.
Allow more sweeps and inspect the individual histories.

Use `iterate!(fit, n, pilot.plan)` for a further run. The selected proposal
covariances and schedule stay fixed. The pilot has not advanced your
production chains. Allow separate warmup and check the estimates again
on longer chains with dispersed starts. A sweep with one random path move
attempts an average of one path per hidden person every `length(hidden)`
sweeps. With 1,000 unknown paths and 128 sweeps, about 88% of people
are expected to receive no path attempt in a chain during that comparison.
Inspect `pilot.timing.expected_unattempted_fraction`, the actual number of
changes and the precision of all important answers. See
[choosing moves](operators.md) for manual schedules.

For a fixed follow-up window with hidden paths, set `path_attempts=6`
in `sampling_plan` to try six path updates before the other moves in each
sweep. Or compare one and six with the same questions.

```julia
choices = tune_sampler(rng, fit, questions...; path_attempts=(1, 6))
display(choices.timing)
display(choices.plan.path_attempts)
```

Each attempt selects one hidden person uniformly, with replacement.
Here only person 1 has a hidden history, so every attempt selects them.
More attempts cost more per sweep. They can help when a costly rate
update keeps using nearly the same collection of histories.
Check both rate and status estimates. Use the whole plan in
`iterate!(fit, n, choices.plan)` so the count takes effect.

### How many dates change together?

A one-pass fit conditions on a known list of cases. A random walk proposes
new dates near the current dates. With many observations, changing them all
at once can make a whole proposal fail because one date conflicts with a
report, a parent or a genetic sample. A plan groups about ten dates at a
time and shuffles the groups on each sweep. Each group needs a likelihood
evaluation. Use `strategy=:course, event_batches=20` to request 20 groups
or `event_batches=1` for one joint proposal. Calling `iterate!` directly
with a numeric date scale still defaults to one group.

For a one-pass PhyloILM, `strategy=:coupled` proposes source assignments
with the affected acquisition dates. The genetic evidence still enters
the decision. When you ask about order or sources, the automatic pilot
includes this option alongside separate proposals. With two or more
movable acquisitions and finite bounds, try `strategy=:linked` to
propose linked dates and transmission reversals after the date batches.
A one-pass ILM uses temporary sources. To update paired dates directly use
`strategy=:paired`. These extra moves need distinct dates. Keep the batch
proposal alone for zero latency.

Conditional questions for the same person and time share one status
calculation. Questions about possible parents of the same acquisition also
share a calculation. The pilot counts that time once. If only one path
is unknown and every parameter is fixed, integrating over that path gives
the same status probabilities on every draw.

### When two particular people matter

If you ask whether person 22 was infected before person 83, a uniform
choice of transmission link may rarely visit that pair in a large roster.
For a single pair in order or source questions, `tune_sampler` also tries
`strategy=:focused` where supported. This schedule keeps the general
moves and adds a joint date shift and a reversal for the named people.
A graph with only total hazards uses a paired date shift and a signed
gap instead. In a one-pass fit the extra shift has a width of one fifth
of the batch proposal's standard deviation. This is a starting scale for
the comparison. It is fixed during production.

After reinfection these moves choose one follow-up acquisition per person
uniformly. A missing episode or an absent required link means a skipped
proposal. Use `move_diagnostics` to check actual changes. Frequent switches
can coexist with disagreement about the calendar dates or the genetic
clock. Inspect these separately.

## Limit memory in longer runs

After warmup, use `rows = question_draws!(fit, 1000, pilot.plan)`
to advance your chains and keep just the requested answers. The rows
contain the chain and sweep numbers. The model retains its restart
state and any histories saved before this call. You can repeat the
call in chunks. The `!` means this function changes the fit.
`question_draws(fit, plan)` reads previously saved histories.

Use `every=2, save_every=50` to record answers every second sweep and
also save each fiftieth complete state. To ask about a different person,
reconstruct sources later or estimate reproduction from histories, keep
enough complete states. Numeric answers alone cannot recover a network.

## Reuse a rate calculation

A source contributes `pair[j,i]` when person `j` is infectious and
person `i` is at risk. Keep that weight separate from its unknown multiplier.

```julia
p = (outside=0.5, beta=1.0, recovery=0.5)
terms = (acquire=SourceRates(RateFormula(:outside), RateFormula(:beta) * pair),
         recover=RateFormula(:recovery))
other = EpidemicModel(ILM, g, pop, m.initial, m.window, terms)
h = first(fit.markov_chains).current.history
prepared = prepare_rates(other, h)
@assert prepared(p) ≈ replay(other, h, p).epidemic
display(rate_gradient(prepared, p))
priors = (outside=Gamma(2.0, 0.25), beta=Gamma(2.0, 0.5),
          recovery=Gamma(2.0, 0.25))
unknown = MCMC(other, visits, [false, missing, false];
               hidden=[1], parameters=p, priors=priors)
display(sampling_plan(unknown, InferenceQuestion(:parameter, :beta)))
```

This last model illustrates how to specify priors. Two people and two
tests provide very little information about three rates. A prior describes
plausible values before using these observations. Julia's `Gamma` takes
shape and scale.

Rates use `Float64`. A positive input or product of pair factors that
rounds to zero raises a `DomainError` when evaluated. Rescale rates,
durations and priors together if you change time units. Check calculations
inside a custom rate function too. Once it returns zero the model cannot
distinguish a lost contribution from an impossible contact.

The prepared score keeps the integrated time at risk and the contributions
at jumps. Its derivatives are on the original parameter scale. Add the
other score components for a full fit. Rebuild a standalone preparation if
you change the history, data, coefficient inputs or parent assignments.
Within sampling, supported parameter updates reuse these quantities after
accepted edits. Use `replay(fit, draw)` for a fresh check.

- `RateGibbs(:recovery)` draws a single Gamma rate under the linear
  rate and independent prior assumptions. `RateGibbs(:outside, :beta)`
  can draw two competing rates together even when their contributions
  to an acquisition are unknown. It accounts for each possible source.
- `RateScale(:outside, :beta, :recovery)` changes all three by the
  same factor. Pair it with a move that changes their ratios. Retained
  parents, prior weights and the legacy first-jump normalization can
  change which direct draws are valid.
- For an expensive distance function, `LocalRate(f; parameters=(:range,),
  states=false, period=false, cache=4096)` retains up to 4,096 computed
  values per chain until the range changes. Disabled arguments arrive
  as `nothing`. The population and captured data must stay fixed. A cheap
  lookup or a continuously changing range may leave little to reuse.
- Inspect `prepared.backends`. Use `backend=:table` for a general reference
  or try `backend=:blocks` with a dense zero-diagonal matrix. Each block
  groups calculations at the original event times. Block size, roster size
  and available memory all affect cost.

## Two ways to summarize reproduction

```julia
r = estimate_Rt([0, 1, 3, 2, 4, 1], [0.75, 0.25];
                imported=[2, 0, 0, 1, 0, 0], prehistory=[0, 0],
                prior=Gamma(2.0, 0.5), window=3)
display(r)
```

An instantaneous reproduction number describes how much onward
transmission to expect if current conditions persist. This calculation
uses a renewal model. A local infection contributes to the numerator.
Both local and imported infections earlier in the series generate
infectious pressure. The generation interval is the time between the
infections of a source and its recipient. Here 75% of its probability
is in lag one and 25% in lag two. Use the same time unit as the bins.
The three-bin windows overlap. Each estimates one reproduction number.

With local count `L`, total infectious pressure `P` and a Gamma prior
with shape `a` and scale `b`, the posterior shape is `a + L` and the
posterior scale is `1 / (1/b + P)`. This uses the conditional Poisson
incidence model of [Cori and colleagues](https://doi.org/10.1093/aje/kwt133)
with [imported infections](https://doi.org/10.1016/j.epidem.2019.100356).
Look at `status` before interpreting an estimate. No infectious pressure
and no local cases leave the prior unchanged. Local cases at zero pressure
conflict with the model. The intervals are conditional on the specified
generation interval and recording assumptions.

For dated acquisitions, pass `estimate_Rt(rng, fit, edges, Gamma(2.0, 1.0))`
with suitable edges and a generation distribution in the same time units.
It uses exact infection times and integrates infectious pressure over each
window. Supply any relevant pre-entry acquisition times via `prehistory`.
The second-stage posterior averages over retained histories and sources.
It leaves the fitted individual-level model unchanged. Confirm that
external acquisitions really are introductions, or specify `external=:local`
if all acquisitions should count as local.

For a different question, `cohort_reproduction(rng, fit, edges)` groups
episodes by acquisition date and counts their direct offspring through
the follow-up cutoff. Include episodes with no children. This needs episode
links or a decomposition for sampling them. A late cohort has less time
to generate observed children. Inspect `active_at_cutoff` and `nonempty`
before interpreting an apparent decline. A reporting delay can also hide
recent infections. [Gostic and colleagues](https://doi.org/10.1371/journal.pcbi.1008409)
discuss common sources of bias.
