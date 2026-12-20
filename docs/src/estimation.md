# From a question to an estimate

A person tests negative at two visits. A second person is known to have
acquired infection between them. Was the first person ever infected?
Could they have been the source of the second person's infection?

The following example uses a susceptible–infectious–susceptible (SIS)
model. Each person can acquire infection again after recovery. An infected
person is immediately infectious. A rate is a chance per unit of time
in the limit of a short interval. Rates can be greater than one.

## How does another person's illness change the answer?

Person 1 (A) tests negative twice, missing one visit. Person 2 (B)
acquires infection at a known time. Both start susceptible, acquire
infection from outside at rate 0.5 and recover at rate 0.5 per day.
Being infectious adds 1 per day to the other person's acquisition rate.

```@raw html
<div class="pg-lab" data-activity="interaction"></div>
```

The chance A is infectious just before B acquires infection changes
at each step. With only incoming risk it is 24.57%. A's negative tests
reduce it to 9.39%. Each extra day B stayed susceptible while A was
infectious adds a survival factor of ``\exp(-1)``, reducing this to
7.84%. At the moment B acquires infection, the rate is three times as high
if A is infectious. Combining the waiting and the event gives **20.33%**.

At that instant A would account for two thirds of the pressure on B
when infectious and none otherwise. Multiplying gives about **13.55%**
that A infected B. This is a useful independent check of a sampled
transmission network. [See the small matrix calculation](../../test/interaction_oracle.jl).

## Fit the same study in Julia

```@example estimate
using Pathogen, StableRNGs
rng = StableRNG(723)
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
nothing # hide
```

We take B’s entire path as given. B is susceptible until day `u`,
then infectious until follow-up ends. We deliberately start four
chains with different numbers of jumps for A. With ordinary study data,
use [guided starts](trajectories.md) to construct supported paths.

```@example estimate
for times in ((), (0.2,), (0.2, 0.7), (0.2, 0.7, 1.1))
    events = [Event(1, 2, :acquire, u)]
    for (k, t) in enumerate(times)
        push!(events, Event(k+1, 1, isodd(k) ? :acquire : :recover, t))
    end
    start!(rng, fit; history=History(g, m.initial, m.window, events))
end

length(fit.markov_chains)
```

## Name the quantities of interest

| Question | Meaning |
|:--|:--|
| `:ever, 1` | Did A acquire infection at least once **during follow-up**? |
| `:infectious, 1` | Is A infectious at the end? Use `time=t` for an earlier visit. |
| `:episodes, 1` | How many times did A acquire infection? |
| `:source, 2, 1` | Given B’s first follow-up acquisition, was A the source? Use `0` for outside pressure. |
| `:date, 1` | When did A first acquire infection, given it happened? |
| `:order, 1, 2` | Did A acquire infection before B, among histories where both did? |
| `:parameter, :beta` | What value did the unknown parameter `beta` take, in a fit that estimates it? |

Request one or several answers. `sampling_plan` combines a schedule
of moves with an **estimator**, the calculation applied to the resulting
draws. Each sweep applies the schedule once to every chain.

```@example estimate
questions = (InferenceQuestion(:ever, 1), InferenceQuestion(:infectious, 1),
             InferenceQuestion(:source, 2, 1), InferenceQuestion(:date, 1))
plan = sampling_plan(fit, questions...)
plan
```

Run a short check. Row 1 holds the starting state and the next 200
rows are warmup. With all sweeps saved, `burnin=201` drops these rows.

```@example estimate
iterate!(fit, 1000, plan)
answers = posterior_estimates(fit, plan; burnin=201)
@assert isapprox(answers.estimate[1:2], [0.523070, 0.279601]; atol=1e-5)
answers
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

The third question asks whether A infected B. B’s first acquisition
is certain, so the overall probability and the probability given that
acquisition are both about 13.55%.

For a second episode, `InferenceQuestion(:source, 2, 1; episode=2)`
asks whether A was the source **given that B had a second acquisition
during follow-up**. Suppose it occurs in 40% of histories and A is the
source in 60% of those. Then the overall probability of this transmission
is **0.40 × 0.60 = 24%**. Use `occurrence` for the first factor and
`estimate` for the second. With no such episode in any draw, the source
given that episode is unknown.

The fourth question gives the mean first acquisition
date among histories with at least one acquisition by person 1. Read
`occurrence` beside the date. `question_draws(fit, plan)` keeps missing
dates on the original sweep numbers. Specify an estimator in the question,
for example `InferenceQuestion(:ever, 1; estimator=:draw)`, to inspect
sampled indicators. An ILM keeps no sampled source. Use matched histories
and parents for questions about transmission chains.

## How the status calculation uses later evidence

The calculation follows one person's possible states forward to the
question time. It keeps track of whether that person has **ever**
acquired infection. It also works backwards from the end to find how
well each state at the question time explains subsequent observations
and the other people's paths. Multiply these weights and normalize to
obtain a probability. The [trajectory example](trajectories.md) explains
how people who stay susceptible contribute to the calculation.

!!! note "Why a very small probability can matter"
    Suppose reaching infectiousness requires seven successive transitions,
    all at rate 0.001. Nobody recovers. Given that a perfect test finds
    someone infectious at time one, what is the chance that they were
    infectious halfway through? If ``F`` is the distribution function of
    the sum of the seven waiting times, the answer is
    ``F(0.5)/F(1) \approx 0.007816``. Both probabilities in that ratio
    are tiny. An approximation with a small **absolute** error can still
    change the ratio substantially. Pathogen expands the matrix exponential
    using nonnegative terms after a common shift. It sums enough terms
    to include paths through every reachable stage, retains additional
    terms for repeated jumps and uses logarithms for extremely small
    weights. The common shift cancels when the probabilities are normalized.

## Compare schedules before a longer run

```@example estimate
pilot = tune_sampler(rng, fit, questions...; warmup=40, sweeps=160)
(ranked=pilot.ranked, selected=pilot.selected, strategy=pilot.plan.strategy)
```

Timing depends on the machine, so the selected schedule can change
between runs. Inspect the result on your own machine.

```@example estimate
pilot.timing
```

A pilot is a short preliminary run. Each candidate starts on private
copies of your chains. The generator passed to `tune_sampler` supplies
the pilot seeds. Production continues the streams saved with the four
chains. The pilot tests complete sweeps and estimates
Monte Carlo error, the variation caused by finite sampling time.
It compares the largest scaled error across the questions, accounting for
computation time. It can use a sampled indicator for one question and
a conditional probability for another. Inspect `pilot.comparisons`, `pilot.moves` and `pilot.skipped`.
A constant trace may reflect a
known value, a rare event or a stuck chain. Check `ranked` and inspect the
traces. An unranked plan is a starting suggestion. Missing episodes, a
flat chain or equal batch means for a varying quantity can prevent a
meaningful comparison.

A short run can contain an episode on every sweep even when an empty
path has positive probability. For a date, source or order, check the
`occurrence` and `occurrence_mcse` columns. For a source question,
`occurrence` is the fraction of draws with the requested **recipient
episode**, whatever its source. For order, both requested acquisitions
must occur. If every draw supplies an
answer and the model information does not establish that the required
episodes must occur, the pilot leaves the occurrence error missing.
Allow more sweeps and inspect the individual histories.

For example, suppose an initially susceptible person acquires infection
at constant rate two over one time unit. The chance of an acquisition is
about 86.5%. Even eight independent histories will all have an acquisition
about 31% of the time. Their dates can vary despite the lack of information
about how often the history should be empty. A fixed case list, a required
acquisition or a positive test with no false positives in an episode-only
state can make an episode certain. Other convincing evidence may still
leave a pilot unranked.

The pilot compares averages over batches of consecutive draws and warns
about disagreement between starts. In this fixed-window example it
scales date errors by follow-up length. For one-pass reports it uses
the delay bounds when available. It scales parameter errors by the
prior standard deviation where available. The comparison uses the
largest squared scaled error across questions times the measured seconds.

The flag `pilot.ranked` means a comparison was possible. Check
`pilot.plan.notes` before using the result. If one estimate differs from
another by more than three times the sum of their estimated Monte Carlo
standard errors, the plan names the two candidates. This check includes
the chance of the episode occurring. It is a warning about sampling
noise, with no formal significance level. All candidates could miss the
same plausible set of histories.

Use `iterate!(fit, n, pilot.plan)` for a further run. The selected proposal
covariances and schedule stay fixed. The pilot has not advanced your
production chains. Allow separate warmup and check the estimates again
on longer chains with dispersed starts.

### Has everyone had a chance to change?

A sweep with one random path move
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

```@raw html
<div class="pg-lab" data-activity="coverage"></div>
```

A new attempt can pick the same person. For ``n`` unknown paths and
``a`` independent uniform attempts, an individual still has probability
``(1-1/n)^a`` of receiving no attempt. Coverage is about the opportunity
to move. [Check actual changes](diagnostics.md) and the precision of
answers on the resulting chains.

### When a precise pilot gives the wrong impression

We repeated a pilot four times on the same [simulated SIS outbreak](choosing.md).
Of 24 people, 21 had a test scheduled every three days over 18 days.
Each comparison began with the same four chains. We tried forward and
conditional updates, with one or six attempts per sweep. We asked about
the rate of infectious contact, measured per infectious person per day.

Twice, the pilot preferred one forward attempt. In one of those runs,
the estimated rate was 0.384 with a Monte Carlo standard error of 0.006.
Six conditional attempts gave 0.452 with an error of 0.009. The estimates
were far enough apart to trigger the warning. It appeared in both runs
that chose one forward attempt.

With fresh random streams and about 23 seconds per schedule, the two
estimates were 0.441 and 0.447. Even then the forward chains disagreed
about the rate. Their [chain agreement statistic R̂](diagnostics.md)
was 1.053, above the usual 1.01 warning level. The conditional chains
had a value of 1.005. Both fell short of 400 effective draws for the
centre of the distribution.

Each pilot used 256 warmup sweeps and 512 measured sweeps per chain.
The longer comparison used the same records and counted sampling and
extraction time after warmup. The numbers illustrate how a chain can
look precise while exploring too little. They give no rule for how
many sweeps will suffice in another outbreak.

### How many dates change together?

A one-pass fit holds the set of cases fixed. Keep [everyone at risk](decisions.md)
in the population, including people known to have stayed susceptible.
A random walk proposes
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

```@example estimate
rows = question_draws!(fit, 100, pilot.plan; every=2, save_every=50)
@assert nrow(rows) == 50 * 4 * length(questions)
first(rows, 4)
```

Recording uses absolute sweep numbers divisible by the interval. Each
call returns the new numeric answers. If a calculation fails, the fit
keeps its earlier checkpoint. A supplied random generator or callback
can have advanced. Keep the plan and recording settings with the
analysis so you can continue it.

For one serial chain, keep the [random number generator](computation.md)
with the fit if you supply one. Pass it again as the first argument to
`question_draws!`. Recreating it with the original seed would repeat the
beginning of its stream. In the one-pass interface, a single serial
chain uses Julia's default generator when you omit that argument.
Unrelated random draws can then change the continuation.

In a [fixed-history comparison](https://github.com/jangevaare/Pathogen.jl/pull/63)
with 73 people, four chains and 2,048 sweeps each, we estimated two
rates. Saving each history left a 33.5 MiB fit. Recording just the
rates left a 0.16 MiB fit and a 0.77 MiB table. Both gave the same
numeric draws with matched random streams. These are object sizes from
`Base.summarysize` on Julia 1.13.5. The program also needs working
memory while it runs.

Each returned table grows with the number of questions, saved sweeps
and chains. To limit memory, process or write each table before calling
`question_draws!` again. Keep chain and sweep identifiers for
diagnostics.

See [how to compute rates](computation.md) for a model with uncertain
transmission and recovery rates, and [reproduction over time](reproduction.md)
for a summary that requires more than a table of individual questions.
