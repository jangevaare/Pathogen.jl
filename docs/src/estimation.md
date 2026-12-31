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
using Pathogen, StableRNGs, DataFrames
rng = StableRNG(723)
T = log(4.0)
pop = Population(DataFrame(id=1:2))
pair = [0.0 1.0; 1.0 0.0]
disease = SIS(SourceRates(0.5, pair), 0.5)
m = ILM(pop, disease; initial=[:S, :S], window=(0.0, T))
visits = VisitSchedule([(1, T/3), (1, 2T/3), (1, T)];
                       sensitivity=0.8, specificity=0.9, missed=[false, true, false])
u = 0.6762752085397787
fixed_paths = Dict(2 => [Event(1, 2, :S => :I, u)])
problem = InferenceProblem(HistoryObservations(m, visits, [false, missing, false]); fixed_paths)
nothing # hide
```

We take B’s entire path as given. B is susceptible until day `u`,
then infectious until follow-up ends. The pilot will prepare four supported starting histories for A.

## Name the quantities of interest

| Question | Meaning |
|:--|:--|
| `EverInfected(1)` | Did A acquire infection at least once **during follow-up**? |
| `InfectiousAt(1, T)` | Is A infectious at the end? Use `InfectiousAt(1, t)` for an earlier visit. |
| `EpisodeCount(1)` | How many times did A acquire infection? |
| `InfectedBy(2, 1)` | Given B’s first follow-up acquisition, was A the source? Use `0` for outside pressure. |
| `InfectionDate(1)` | When did A first acquire infection, given it happened? |
| `Before(1, 2)` | Did A acquire infection before B, among histories where both did? |
| `ParameterValue(:beta)` | What value did the unknown parameter `beta` take, in a fit that estimates it? |

Request one or several answers. `recommend` combines a schedule
of moves with an **estimator**, the calculation applied to the resulting
draws. Each sweep applies the schedule once to every chain.

```@example estimate
questions = (EverInfected(1), InfectiousAt(1, T), InfectedBy(2, 1), InfectionDate(1))
plan = recommend(rng, problem, questions...; chains=4, pilot=(refine=1, warmup=4, sweeps=8, batches=2))
plan
```

The fit stores the starting history and the 800 production draws for each chain.
The default selection skips the starting history. Warmup has already been discarded.

```@example estimate
fit = infer(StableRNG(724), problem, plan; warmup=200, sweeps=800)
answers = posterior_estimates(fit)
answers
```

The missed visit is ignorable in this example. Sensitivity is the
probability of a positive result while infectious. Specificity is the
probability of a negative result while susceptible. Both rates and test
properties are fixed. Person 2's supplied path stays fixed. Inspect the four starting histories in `plan.starts` to see how much they differ for person 1.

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

For a second episode, `InfectedBy(2, 1; episode=2)`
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
for example `EverInfected(1; estimator=:draw)`, to inspect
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

With a complete SI roster, a first positive inspection might tell you
that a plant acquired infection between days 56 and 70. For
`InfectiousAt(1,63)`, Pathogen integrates the density of that plant's
acquisition date on each side of day 63. The result can differ from
one half. The rate of infection changes when another plant becomes
infectious, and the selected plant may itself have infected later cases.
The calculation averages over all possible parents even on a TNILM draw.

This option needs a nonzero `CaseReports` window, fixed follow-up and
separate local, time-independent source rates. It supports hard report
bounds alone, distinct event dates, no fixed paths and no network prior.
For other bounded paths use the sampled status. An explicit
`estimator=:draw` also keeps the answer paired with that draw's dates
and network.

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

Here `tune_sampler` is a second, optional comparison from the current
chain states. It calls the same pilot as `recommend`. Every schedule
starts from copies of those states with separate random streams.
The original chains remain available for continuation. The pilot tests complete sweeps and estimates
Monte Carlo error, the variation caused by finite sampling time.
It compares the largest scaled error across the questions, accounting for
computation time. It can use a sampled indicator for one question and
a conditional probability for another. Inspect `pilot.comparisons`, `pilot.moves` and `pilot.skipped`.
A constant trace may reflect a
known value, a rare event or a stuck chain. Inspect `pilot.traces`. A
known constant can have zero error. A run of identical answers cannot
establish that the answer is constant. Missing episodes, a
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
about disagreement between starts. Date errors are divided by the
length of follow-up. It scales parameter errors by the
prior standard deviation where available. The comparison uses the
largest squared scaled error across questions times the measured seconds.

For an average conditional on occurrence, let ``I`` mark draws with a
defined value ``x``. The pilot estimates the error of the ratio
``\sum I x / \sum I`` from batches of ``I(x-\bar x)/\bar I``, using
zero in missing rows. This keeps gaps between episodes on the chain's
original clock. A second calculation checks the occurrence probability
itself. Batch means require sufficient mixing and enough long batches.
See [Flegal and Jones (2010)](https://doi.org/10.1214/09-AOS735).
A short pilot provides a screening estimate. The [NIMBLE comparison
of parameter blocks](https://r-nimble.org/manual/cha-mcmc.html) instead
looks at effective draws per second for the slowest model variable.

The flag `pilot.ranked` means at least two schedules provided usable
errors for every question. `pilot.assessed` means one schedule supplied
usable errors. On its own, that schedule can still support a comparison
of estimators. Inspect `pilot.schedule_comparisons` and
`pilot.estimator_comparisons` separately. Check
`pilot.plan.notes` before using the result. If one estimate differs from
another by more than three times the sum of their estimated Monte Carlo
standard errors, the plan names the two candidates. This check includes
the chance of the episode occurring. It is a warning about sampling
noise, with no formal significance level. All candidates could miss the
same plausible set of histories.

After a ranking, the selected proposal covariances stay fixed. A lone
eligible schedule retains its original covariance settings and can
adapt during production warmup. For a new run use
`infer(StableRNG(725), problem, pilot.plan; warmup=200, sweeps=800)`.
To continue the existing chains, keep using their original `fit.plan`.
Check the estimates again on longer chains with dispersed starts.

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

Each sweep starts with a fresh random order of the hidden roster.
When an update exhausts the list, it starts another shuffle. Here
only person 1 has a hidden history, so every attempt selects them.
More attempts cost more per sweep. They can help when a costly rate
update keeps using nearly the same collection of histories.
Check both rate and status estimates. Use the whole plan in
`iterate!(fit, n, choices.plan)` so the count takes effect.

```@raw html
<div class="pg-lab" data-activity="coverage"></div>
```

For one random path move with ``k`` attempts, a given person among
``n`` hidden people has probability ``(1-\min(k,n)/n)^s`` of receiving
no attempt in ``s`` sweeps. Each random path move in an explicit
schedule starts a separate shuffle. The pilot includes them all when
calculating coverage. It excludes attempts aimed at a fixed person.
[Check actual changes](diagnostics.md) and the precision of the answers
as well as the opportunity to move.

### When a precise pilot gives the wrong impression

We repeated a pilot four times on the same [simulated SIS outbreak](choosing.md).
Of 24 people, 21 had a test scheduled every three days over 18 days.
Each comparison began with the same four chains. We tried forward and
conditional updates, with one or six attempts per sweep. These earlier
pilots selected people independently at every attempt. We asked about the
rate of infectious contact, measured per infectious person per day.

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
If onset is exactly two days after exposure, one free date determines
both events. With a two-to-four-day delay, both dates can vary. A pinned
date is never selected. The planner compares three amounts of work on
the remaining `n` groups.

| Strategy | Groups tried per sweep | With 314 dates |
|:--|:--|--:|
| `:dates` | One at random | 1 |
| `:date_batch` | A random sample of `ceil(sqrt(n))` distinct groups | 18 |
| `:date_pass` | Every group in a random order | 314 |

When two rules give the same work, the planner measures that schedule
once. Each attempt uses the same [date proposal](@ref "Visit one date or the whole roster").
Acceptance is decided separately for each group. A sweep also runs any
parameter and parent updates in the schedule. A pass can be expensive.
Inspect `pilot.timing` for attempted and changed dates across chains,
the mean fraction of groups each chain left untouched, elapsed seconds
and bytes used by the measured traces. With a single random attempt,
10,000 sweeps average only about 32 attempts per date, before rejection.
For a fixed number ``k`` of distinct groups per sweep, a given date is
missed over ``s`` sweeps with probability ``(1-k/n)^s``.

A date strategy can appear more than once. When you ask about an
estimated input to a rate coefficient, the automatic pilot can try
both two and six `RateAllocation` passes per sweep. A `rate_passes`
value of zero means the schedule has no such move. Use `schedule_id`
to join each timing row to its moves, traces and comparisons, or to
look up the chain seeds in `pilot.seeds`. A strategy excluded before
it gets seeds has a missing ID in `pilot.skipped`. Each `candidate`
in `pilot.comparisons` pairs a schedule with a choice of estimators.
Several candidates can use the same draws.

For a compatible SIR case series, the planner can also compare a
conditional update of the dates given parents. For an SI series with
unassigned dates, use `UnorderedCaseDates` to bind the evidence. Only
the assignment can change, so the automatic plan exchanges case paths.
With three or more cases, half of the proposals shuffle all assignments
uniformly. For example, zero infection rates can rule out every pair
exchange while allowing a cyclic permutation of three cases. When few
orders are possible, check that chains visit different orders since a
uniform shuffle may rarely find another feasible assignment.

Conditional questions for the same person and time share one status
calculation. Questions about possible parents of the same acquisition also
share a calculation for each method. If two questions use different
methods, the pilot charges once to read saved links and once to average
over possible parents. Use the same method for every parent in a ranking.

For `IntroductionCount()`, `TransmissionRoute` and `ReproductionNumber` a
TNILM pilot also compares the recorded parents with averaging over all
their possible assignments. Without a pilot these questions use the saved
network. When the pilot chooses to average, `posterior` still returns the
full count distribution. The extra pass to compute that distribution is
outside the pilot timing. Use `estimator=:draw` to keep the realized count
or route together with other answers from the same network.

If only one path is unknown and every parameter is fixed, integrating over that path gives
the same status probabilities on every draw.

### When two particular people matter

If you ask whether person 22 was infected before person 83, a uniform
choice of transmission link may rarely visit that pair in a large roster.
For a single pair in order or source questions, `tune_sampler` also tries
`strategy=:focused` where supported. This schedule keeps the general
moves and adds a joint date shift and a reversal for the named people.
A graph with only total hazards uses a paired date shift and a signed
gap instead. The planner omits these extra moves when dates are linked
by exact elapsed times.

After reinfection these moves choose one follow-up acquisition per person
uniformly. A missing episode or an absent required link means a skipped
proposal. Use `move_diagnostics` to check actual changes. Frequent switches
can coexist with disagreement about the calendar dates or the genetic
clock. Inspect these separately.

## Limit memory in longer runs

After warmup, use `rows = question_draws!(fit, 1000, fit.plan)`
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
rows = question_draws!(fit, 100, fit.plan; every=2, save_every=50)
@assert nrow(rows) == 50 * 4 * length(questions)
first(rows, 4)
```

Recording uses absolute sweep numbers divisible by the interval. Each
call returns the new numeric answers. If a calculation fails, the fit
keeps its earlier checkpoint. A supplied random generator or callback
can have advanced. Keep the plan and recording settings with the
analysis so you can continue it.

For one local chain, keep the [random number generator](computation.md)
with the fit if you supply one. Pass it again as the first argument to
`question_draws!`. Recreating it with the original seed would repeat the
beginning of its stream. If you omit the generator, both one-pass
and fixed-window chains continue their own stored streams.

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
