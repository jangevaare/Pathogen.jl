# What did surveillance record?

An infection can clear between visits. A person who would report a
symptom might recover before an appointment. Surveillance is the process
that produces the records we see. Include it in both simulation and
fitting, alongside the [process that generates infections](histories.md).

## Interpreting absence

| Record | What it tells us | How to enter it |
|:--|:--|:--|
| Positive or negative test | Evidence about detectable states on that date | `true` or `false` |
| Missed scheduled test | Evidence about attendance, with no test result | `missing` with a compatible attendance rule |
| No coverage | No visit or report could be recorded then | Omit that visit or interval of coverage |
| No report during coverage | An onset could have been missed, delayed or absent | Include coverage and supply no report for that person |
| Known never infected after entry | The history itself is constrained | Use an empty fixed path for an initially susceptible person |
| Roster member with no records | Their history can still affect others | Leave their path unspecified |

A gap in surveillance leaves the disease process running. Dates of
observations do not ordinarily tell us the exact dates of infection.

Sometimes an entire outbreak only enters a dataset after enough
people report. That is another level of observation. See what happens
when [a reporting threshold applies to either of two groups](voyages.md).

## Scheduled tests

Consider a two-person study. Person 1 misses the first test. Person 2
tests positive on day two and negative on day four. We take attendance
as given. **Sensitivity** is the chance of a positive result in a
detectable state. **Specificity** is the chance of a negative result in
any other state.

```@example clinic
using Pathogen, StableRNGs, DataFrames
using Distributions: Uniform, Beta
rng = StableRNG(104)
pop = Population(DataFrame(id=1:2))
disease = SIS(SourceRates(0.2, [0.0 0.4; 0.4 0.0]), 0.5)
model = ILM(pop, disease; initial=[:S, :I], window=(0.0, 4.0))
schedule = VisitSchedule([(1, 1.0), (2, 2.0), (2, 4.0)];
    sensitivity=(i, time, p) -> p.sensitivity,
    specificity=0.9, missed=[true, false, false])
tests = [missing, true, false]
p = (sensitivity=0.85,)
fixed = MCMC(model, schedule, tests; parameters=p)
nothing # hide
```

Each visit uses the state just after any jump at that time. Set
`positive_states` to change what the test targets. The default is `[:I]`.
A test able to detect a latent infection could use `[:E, :I]` in SEIR.

With this attendance pattern the missed visit carries no disease
information. Alternatively, a number or callback `(i, time, p) -> probability`
for `missed` supplies the probability of missing each visit. Attendance
may then inform estimated parameters. Both versions assume attendance
is independent of the hidden history given those inputs. Use a joint
observation model if people with symptoms are more likely to attend.

### Treat a test property as uncertain

A **prior** describes uncertainty before using these data. Add a prior
for a name in `parameters` to estimate it. A `Beta(17, 3)` prior has
mean 0.85 and allows a range of test sensitivities. The small example
has very few test results. The choice of prior can have substantial
influence.

```@example clinic
problem = InferenceProblem(HistoryObservations(model, schedule, tests);
                           parameters=p, priors=(sensitivity=Beta(17, 3),))
plan = recommend(StableRNG(105), problem, ParameterValue(:sensitivity);
                 chains=4, pilot=(refine=1, warmup=4, sweeps=8, batches=2))
display(plan)
uncertain = infer(StableRNG(106), problem, plan; warmup=5, sweeps=20)
draw = last(first(uncertain.markov_chains).draws)
@assert logtarget(uncertain, draw.state) ≈ sum(draw.components)
draw.parameters
```

The printed number is a single draw. For inference use longer runs and
[check several chains](diagnostics.md). To generate new observations
with the same mechanism, supply the test property explicitly. When
refitting simulated data, `MCMC` receives the model, law and results.
It does not learn the true parameter values from the simulation.

```@example clinic
sim = simulate!(rng, Simulation(model, p))
recorded = observe(rng, sim, schedule)
another = MCMC(recorded; parameters=p)
recorded.data
```

## Reports with uncertain delays

An **onset** here is a chosen transition such as symptom onset. A report
is attempted with probability ``p``, then delayed by a random amount.
The study can record the report only if it arrives during coverage.
A cumulative distribution function ``F(d)`` gives the probability that
the delay is at most ``d``. With one onset at ``u``, uninterrupted
coverage from onset through ``T`` and no suppression,

```math
\Pr(\text{no report}\mid u) = 1 - p F(T-u).
```

Try recording a report only before recovery. Then change the delay law
so all attempted reports are early enough. Watch what happens when
coverage ends before recovery.

```@raw html
<div class="pg-lab" data-activity="reports"></div>
```

A person has an onset at day one and recovers on day three. An attempted
report usually has a delay uniformly distributed over the next four days.
Cover all four days in the example below. The probabilities of silence
are 40%, 70% and 40% under the three different rules.

```@example clinic
person = Population(DataFrame(id=[1]))
single = ILM(person, SIS(0.2, 0.5); initial=[:S], window=(0.0, 5.0))
known = History(single,
    [Event(1, 1, :S => :I, 1.0), Event(2, 1, :I => :S, 3.0)])
function silence(; coverage=[(1.0, 5.0)], suppress_on=Symbol[], force=false)
    reports = DelayedReports([:S => :I], Dict(1 => coverage);
        delay=Uniform(0, 4), detection=0.6, suppress_on, force)
    exp(observation_loglikelihood(known, reports, Report[]))
end
@assert silence() ≈ 0.4
@assert silence(suppress_on=[:I => :S]) ≈ 0.7
@assert silence(suppress_on=[:I => :S], force=true) ≈ 0.4
silence(coverage=[(1.0, 2.0), (3.0, 5.0)])
```

With a one-day gap only three of the four days are covered. The final
result is ``1 - 0.6 \times 3/4 = 0.55``. Overlapping intervals count
once. Late entry removes the probability of delays ending before coverage
begins. Under `suppress_on`, reports must precede the first subsequent
transition of a listed type. With `force=true` the delay distribution
is conditioned on meeting that deadline when it exists. The normalization
divides by the probability of meeting the deadline. There is no such
conditional distribution if that probability is zero. The probability
of attempting a report and the surveillance intervals still apply.

For delay or detection that varies by severity, provide a callback
`(history, onset, parameters) -> value`. The [severity example](../examples/progression/progression.ipynb)
estimates ascertainment, the chance an episode comes to attention.
The reporting law assumes no false reports and requires an onset
transition in the underlying history. An entry state alone
does not trigger a report.

### Several eligible onsets

By default `DelayedReports` uses the first qualifying onset per person.
With `recurrent=true`, each qualifying onset can produce one report
independently given the path and parameters. `Report(1, 2.5; occurrence=2)`
refers to person 1's second qualifying onset. Without an ordinal the score
sums over admissible one-to-one matches and includes silence for unreported
onsets. Widely separated episodes can rule out many matches. The worst
case grows exponentially with the number of unlabelled reports per person.

## Combine reports and tests

Use `IndependentObservations` only if knowing one result gives no
additional information about the other once the history and parameters
are known. A test performed because someone reported symptoms may
need a joint model. Count each measurement once.

```@example clinic
reports = DelayedReports([:S => :I], Dict(1 => [(0.0, 4.0)]);
    delay=Uniform(0.0, 1.0), detection=0.6, recurrent=true)
law = IndependentObservations(schedule, reports)
combined = MCMC(model, law, (tests, [Report(1, 2.5)]); parameters=p)
start!(rng, combined; initializer=GuidedStart())
first(combined.markov_chains).current.history
```

Use `CallbackObservation(simulate, score; support=...)` for other designs.

- `simulate(rng, history, parameters)` generates the records.
- `score(history, data, parameters)` returns their normalized log
  probability or log density, including missingness or silence as
  appropriate. Unsupported data have log score `-Inf`. A continuous
  delay density can be infinite at zero. Model rounded dates by integrating
  over their recorded intervals. Initialization requires a finite score.
- An optional `support(history, data, parameters)` checks feasibility.
  It cannot replace normalization of the probability law.

Callbacks see the history without assigned transmission links. For a
roster of size `n`, person `i`'s `k`th jump is given the identifier
`i + (k-1)*n` in the callback copy. Avoid using identifiers to carry
statistical information. The [hospital example](endpoints.md) implements
an observation model for whole days.

## Fix just the dates you know

Here B's path is known. A acquired infection on day 1.25 but the later
course is unknown. Pinning a date enforces equality, which ordinary
continuous simulation would almost surely miss.

```@example clinic
fixed_paths = Dict(2 => [Event(2, :I => :S, 3.0)])
known = InferenceProblem(model; fixed_paths, constraints=[EventWindow(1, :S => :I, 1.25)])
plan = recommend(StableRNG(107), known, EpisodeCount(1); chains=2, pilot=(refine=1, warmup=4, sweeps=8, batches=2))
display(plan)
pinned = infer(StableRNG(108), known, plan; warmup=5, sweeps=20)
collect(events_for(first(pinned.markov_chains).current.history, 1))
```

`EventWindow(1, :I => :S, 1.5, 2.5; occurrence=2)` requires a second
recovery in the specified interval. The ordinal counts occurrences of
that change of state. A window supplies **hard support**, a set of allowed histories.
A probability law for how delays arise supplies additional information
within that set. See [constraints and path sampling](trajectories.md)
and [the earlier delay interface](migration.md).
