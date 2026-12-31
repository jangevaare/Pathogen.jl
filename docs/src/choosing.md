# Choose updates for your outbreak

Suppose a household study enrolled 24 people. Only 18 have a recorded
positive result. Two analyses can use the same records and ask different
questions.

- **How fast did infection spread within the study?** Allow episodes
  to occur between visits. Learn the rate from both the infections
  and the time everyone spent at risk.
- **Did one child infect a sibling?** Explore both infection orders and
  the possibility of an outside source. The child may have had more
  than one episode.

A **sampler** is a set of rules for drawing possible explanations.
A **schedule** is the list of updates on each pass, called a **sweep**.
Choose updates that can change the quantity you care about, then
[check how much it actually changed](diagnostics.md).

```@contents
Pages = ["choosing.md"]
Depth = 2
```

## Ask the planner

You can use the controls on this page without installing anything.
To run the Julia code, use the [documentation project](examples.md).
This includes the random number generator and diagnostics used in
the household study. Run these commands in a terminal from the
repository root, then keep that Julia session open for the examples.

```sh
julia --project=docs -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
julia --project=docs
```

Try this smaller example first. Four people start susceptible. Infection
makes them infectious and recovery makes them susceptible again. In
the first set of records, A has one negative test and D has two. B and C
have no visits. We estimate an outside rate and the extra rate from each
infectious contact. We assume a known recovery rate of 0.24 per day.

Change the records to see what happens when nobody has a test, when
B's first acquisition time is known exactly, or when everyone’s history
is fixed. The last option replaces the test records with a history that
has two episodes for A. Choosing dated sequences adds four illustrative
samples, including one from each of A’s episodes in that history.

```@raw html
<div class="pg-lab" data-activity="planner"></div>
```

These schedules come from [calls to the Julia planner](../examples/plans/questions.jl)
made when the manual is built. Change the question, then read the printed
plan and try the Julia code. These are static inspections. With all
histories known, `Plans.fit` binds `fixed_paths=recorded(model)` before
planning. Visits, pinned
dates or sequence samples guide the search for starting histories.
Without those records, the model can simulate paths forward.

`recommend` uses the declared rates and records. Inspect
`plan.assessment.outbreak.observed` to see which evidence informed the
plan. The disease graph alone cannot tell you how fast an outbreak
spread. Use the following checks to decide which schedules to compare.

### Give planning a time budget

When you have a study and questions, you can compare a fixed amount of
work or add one soft limit in seconds. The following optional call
includes the search for valid starts, preparation, compilation inside
the planner, warmup, measured sweeps and any optional stages.

Run the [two-person notebook](../examples/sis/sis.ipynb) through the
definition of `problem` and `questions`, then try this planning call.

```julia
plan = recommend(MersenneTwister(52), problem, questions...;
                 chains=4, pilot=(seconds=30, refine=4, warmup=64, sweeps=128, batches=8))
display(plan)
fit = infer(MersenneTwister(53), problem, plan; warmup=2500, sweeps=10_000)
```

A sweep or a callback can finish after the limit. Inspect
`plan.assessment.overrun`. A `StartExhausted` exception reports attempts
and failure reasons for an incomplete start search. Once all starts are
available, a timeout retains the last usable comparison or falls back to
the original schedule. If the comparison excludes that schedule, the first
compatible candidate is the fallback. Only rounds completed by every
competing schedule and chain enter the comparison. Inspect `plan.assessment.sampler.effort`
if measurement began. Production has its own random stream and work budget.

For a fixed number of sweeps, try
`pilot=(threaded=true, refine=4, warmup=64, sweeps=128, batches=8)`.
Start Julia with several threads and use thread-safe callbacks. The
planner can warm up and measure different schedules at the same time.
Each schedule retains its own streams, workspaces and timing. Their
times can add up to more than `plan.assessment.elapsed`. With a shared
`seconds` limit, one schedule or one compute thread, the comparison runs
serially. Check `plan.assessment.sampler.threaded` when a comparison ran.

To repeat a decision, keep the complete plan with the study, production
seed and package environment. For example, use Julia's `Serialization`
in the same trusted environment with any custom callbacks loaded.

```julia
using Serialization
serialize("study-plan.jls", (;problem, plan, seed=53))
saved = deserialize("study-plan.jls")
fit = infer(MersenneTwister(saved.seed), saved.problem, saved.plan;
            warmup=2500, sweeps=10_000)
```

This run copies the saved starts and uses the selected settings directly.
Re-running the pilot with the same seed can give a different decision
because the timing measurements change.

## Match the schedule to the study

A **path** records when one person changed state, possibly several
times. Two updates can replace the entire path while holding everyone
else's path fixed.

- `ResamplePath()` simulates forward from the person's exposure.
  It uses the test results and the consequences for other people's risks
  when deciding whether to keep the proposal.
- `ConditionalPath()` also uses visits and the other people's histories
  while constructing a path. It requires fixed follow-up, distinct
  event times and rates that stay constant between events and declared
  changes. [Read how it handles other evidence](trajectories.md).

| What you see in the field | First comparison to try | What could still go wrong? |
|:--|:--|:--|
| Few tests and many possible unrecorded cases | Compare `strategy=:forward` with `strategy=:conditional`. Both can change the number of infections. | A forward proposal uses the risk of becoming infected. It may struggle to explain infections in other people. Conditioning can be costly when there is little evidence to use. |
| Frequent tests or precise time information | Use `strategy=:conditional`. It can keep an [exact event](decisions.md) in place while changing other dates. | `ResamplePath` cannot update a path with an exact time. Use an interval for a rounded date. |
| One or two plausible sources given the dates and contacts | Try `strategy=:linked` for joint shifts and reversals. You need source rates and at least two people whose acquisition times can move. | Moving a source alone can leave its recipient with no plausible exposure. Check alternative introductions. |
| Different local sources could each explain a tight group of matching sequences | With few contacts, try a [joint parent draw](genetics.md). With many contacts, try one [shared source](transmission-pilots.md) at a time or [genetic tempering](tempering.md). Check movement in both directions. | Other evidence can keep the chains apart. Check exposure from outside and [compare introductions](transmission-pilots.md). |
| A small outbreak has several plausible transmission routes and samples for only some cases | Try [weighted histories](annealing.md) and count complete routes through unsampled people. | A rare route can disappear early. Repeat the fit and vary the way you propose sources. |
| Many people infectious at once | Compare averaging over sources with a network fit if both answer your question. | Many possible parents can each have low probability. For groups of related cases, reconstruct whole networks on each draw. |
| A latent stage or different courses for mild and severe illness | Keep a whole-path update. Try shifting acquisition and infectious onset together if changing one makes transmission impossible. | A date move alone preserves the number of episodes and the branch taken. Detection can differ between branches. |
| One known episode per case with bounded dates | For a one-pass SIR network fit with no network prior, finite static rates and finite nonnegative delay bounds, try `strategy=:sir` for `SIRTimeGibbs`. Compare eligible full date passes below with a pilot. | A fixed case list gives no estimate of hidden cases. The one-pass time convention changes the likelihood. |
| Sequences sampled on different dates | Compare separate risk and substitution updates with a joint update. Try a timed subtree change if a group is hard to reattach. | Changing a date or a parent can change the sequence likelihood. Monitor the clock rate, dates and source indicators independently. |

### A complete roster with uncertain dates

For a one-pass course with complete [`CaseReports`](@ref), moving one event per
sweep can leave many dates untouched during a short pilot. When separate
local source rates are constant between events, `recommend` can compare
two shuffled passes through all free dates.

- `strategy=:case_pass` sums over parents. When an onset or removal crosses
  another acquisition, the acceptance probability accounts for the change
  in that child's possible sources.
- `strategy=:case_sources` keeps a network fixed during the pass. Each
  acquisition must stay inside its parent's infectious period. An ILM draws
  temporary parents. A TNILM restores the conditional network after the pass.

Both passes propose uniformly within the current report, stage and
latency bounds, with a separate Metropolis decision for each free date.
For an eligible SIR course, the static plan selects `strategy=:sir`.
With a pilot, the planner also compares this conditional sweep with the
two shuffled passes when all three apply. The conditional sweep visits
every free date. Its diagnostics count complete sweeps, so the number
of individual date changes is `missing` in the timing table.

The default comparison then covers full passes, including for questions
about the order of two events. To try a targeted reversal as well,
supply `pilot=(sampler=(strategies=(:sir, :case_pass, :case_sources, :focused),),)`
with a question such as `Before(2, 3)` and two movable paths.

A fixed case list makes infectious status at a particular time a question
about the sampled dates. Missing case membership needs an update that can
also change which events occurred.

Automatic full date passes allow up to 64 MiB per active chain for the
table of pair rates. A marginal pass can also use the fixed report windows
to identify which acquisitions a moving date could cross. This takes
up to 6 MiB of extra indices per active chain. The calculation still
checks the current dates for every possible overlap.

Exact durations, a reporting likelihood, a network prior or genetic
evidence require other moves. Under first-event conditioning a case
pass needs everyone susceptible at entry and removed at the end.
See [`CaseTimeSweep`](@ref).

For compatible additive [`RateFormula`](@ref) models, [`RateAllocation`](@ref)
temporarily assigns each jump to a rate component in proportion to its
contribution. With Gamma or zero-based uniform priors, the linear rates
can then be drawn conditionally. For an input such as a distance exponent,
the proposal integrates out those rates before drawing them again. The
component assignments are discarded. They describe terms in a hazard,
whereas retained transmission links describe which episode supplied a case.

`RateAllocation()` makes two passes. Each uses the new rates from the
preceding pass and can update the exponent. In an automatic schedule
with only linear rates to estimate, the same exposure and jump tables
can serve several conditional draws. The planner counts the events that
could switch rate terms and uses that many passes, with a minimum of
two and a maximum of 16. If a coefficient depends on another unknown,
changing that input requires fresh calculations. The static plan then
uses two passes.

When you ask for that input, for example with `ParameterValue(:exponent)`,
the automatic pilot compares two and six rate passes for each eligible
date update. Extra passes give the exponent more chances to move while
the dates are fixed. The pilot checks whether that saves time for your
least precise answer. It spends more time and stores more traces to do
so. With two eligible date updates, one complete comparison round runs
four schedules and 16 rate passes per chain. All four share any time
budget. For a short fit the extra planning can cost more than it saves.
To compare just those date updates at the static pass count, set
`pilot=(sampler=(strategies=(:case_pass, :case_sources),),)`. Supply a
`Schedule` with `RateAllocation(passes=1)` to make just one pass.

When there is one such input, the pilot uses its Gaussian walk acceptance
during warmup to choose a width for each candidate. It pools the chains,
excluding independent prior proposals and the conditional rate draws.
With at least 32 attempts it uses a scalar normal approximation to aim
for about 44% acceptance. An observed fraction within `1/sqrt(attempts)`
of that target leaves the width unchanged. Otherwise the width can shrink
by at most half or grow by at most a factor of two. The pilot then measures
each candidate with its width fixed. A ranked plan keeps the winning
width throughout production. To choose a fixed multiplier yourself,
use `RateAllocation(walk_scale=...)` in a manual schedule.

A rate block can change even if every exponent proposal failed. Check
`move_diagnostics(fit; include_walks=true)` to count the attempts and
acceptances of the Gaussian walk separately from the block.

Inspect `plan.assessment.sampler.timing` for date attempts, changes and
the fraction untouched. Compare the precision of dates, parameters and
source probabilities separately. A high fraction of accepted moves alone
does not establish agreement between chains.

### When the order is unknown

If you know only the total hazard, use `strategy=:paired` to explore
infection order without choosing parents. This requires at least two
people whose acquisition dates can change. For a question about one
specific pair, `:focused` adds extra attempts for those two people.
It keeps the broader moves, including a path update when the number
of episodes can change.

Here is a comparison for two people with uncertain dates. Keep the
visit records fixed. First change the question, then supply rates by
source. You can inspect all three recommendations before fitting.

```@example orderplans
using Pathogen
include("docs/examples/plans/questions.jl")
fit = Plans.fit(:total, :visits)
order = Before(2, 3)
status = recommend(fit, EverInfected(2))
broad = recommend(fit, order)
linked = recommend(Plans.fit(:network, :visits), order)
choices = (status.strategy, broad.strategy, linked.strategy)
@assert choices == (:conditional, :paired, :linked)
choices
```

With visits, the status question selects a conditional path update.
The order question adds paired date moves. With individual source rates,
the planner can also use links to decide which episodes to move together.
To concentrate additional attempts on people 2 and 3, request a focused
plan and inspect its moves and estimators.

```@example orderplans
focused = recommend(fit, order; strategy=:focused)
display(focused)
focused.estimators
```

These defaults use rules. They cannot tell which proposal mixes best
on the observed data. By default, a sweep of a fixed-window fit attempts
paths for half the hidden roster, rounded up and capped at 16. Those
people are distinct. Each sweep starts a fresh shuffle. Check `plan.notes`
for the number of distinct people when choosing `path_attempts`.
Use [a pilot comparison](estimation.md) to measure cost and precision.
Choose tempering or particles explicitly when those methods suit the
question. The planner never switches inference algorithms on its own.

A **source indicator** is 1 in a draw with the specified link and 0 if
the episode occurred with a different source. If the episode is absent,
handle that separately. Read [dates and links](operators.md) for the
conditions under which each operation preserves the fitted distribution.

## Compare visits with the duration of infection

**Sensitivity** is the chance of a positive result when someone in a
detectable state is tested. Here only the infectious state is detectable.
**Episode detection** is the chance of at least one true positive
during the whole infectious period.

Imagine indefinitely repeated visits, an exponential time to recovery
and an infection beginning at a uniformly random time between visits.
Attendance is independent of infection. At each visit, attendance and
the test result are independent of previous visits given the current
state. Here we count only true positives.
People outside coverage have no scheduled chance of detection.

```@raw html
<div class="pg-lab" data-activity="duration"></div>
```

For a four-day mean duration, 94% sensitivity and 90% attendance, testing
every three days catches about 64% of episodes among people on the schedule.
Testing every nine days catches about 34%. In an actual outbreak,
infections can cluster just before or after a visit. The end of
follow-up may interrupt detection. The fit uses the actual calendar
and results.

### Where the calculation comes from

Let ``d`` be the number of days between tests, ``\gamma`` the recovery rate
per day and ``q`` the chance of attending times the sensitivity.
Average the chance of remaining infectious at the next scheduled visit
over the uniform waiting time from zero to ``d``. This gives
``(1-\exp(-\gamma d))/(\gamma d)``. After a failure someone must stay
infectious for ``d`` more days for there to be another chance. Adding up
the probabilities of first detection on visits 1, 2, 3 and so on gives

```math
P(\text{detected}) =
\frac{1-\exp(-\gamma d)}{\gamma d}
\frac{q}{1-(1-q)\exp(-\gamma d)}.
```

With long gaps, look separately at the number of episodes, the chance
of any episode and the state on a visit day. A person can have a
well determined final state and very uncertain earlier infections.
[Integrating over candidate paths](estimation.md) can give a more
precise numerical estimate. It cannot supply evidence that the
surveillance design never collected.

## Consider prevalence and speed of spread

**Infectious prevalence** is the fraction currently able to transmit.
It can be low early in a fast outbreak or high late in a slowing one.
At low prevalence, account for false positives. For example, suppose
100 of 10,000 people tested are infectious. With 94% sensitivity, expect
94 true positives. **Specificity** is the chance of a negative result
when testing someone without detectable infection. At 99% specificity,
expect 99 false positives among the other 9,900 people. Only
about 49% of positive tests would come from infectious people in this
example. Enter the results as tests. An `EventWindow` would require
the specified infection to have occurred.

The **basic reproduction number** ``R_0`` describes onward spread early
in a susceptible population under specified contact and disease assumptions.
It differs from [reproduction through time](reproduction.md).

Let ``\beta`` be the rate of contacts that would transmit infection if
the recipient were susceptible. A person infectious for ``1/\gamma`` days
on average makes ``\beta/\gamma`` such contacts on average. In a large,
initially susceptible population with uniform random mixing and very few
repeat contacts this approximates ``R_0``. In a household, repeated
contacts often reach the same person. A household model needs a
definition that reflects its structure, as discussed by
[Pellis and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC3693038/).

Consider one infectious person in a group of 24. Suppose nobody else
transmits, nobody introduces infection from outside and we count each
recipient only once. A fraction ``w_i`` of this person's contacts go to
recipient `i`. With constant rates the chance of contacting that person
before recovery is ``\beta w_i/(\gamma+\beta w_i)``. Add these probabilities
to get the expected number of distinct recipients.

```@example contacts
include("docs/examples/plans/panels.jl")
function recipients(home)
    weights = PanelStudy.contacts(24, home)[1,:]
    beta, gamma = 0.6, 0.25
    sum(w -> beta*w/(gamma + beta*w), weights)
end
(uniform=recipients(0.0), concentrated=recipients(0.7))
```

The same 2.4 expected attempts yield about 2.17 distinct recipients
under uniform mixing and 1.72 if 70% of contacts are reserved for three
housemates. The remaining contacts still reach anyone, including
housemates. This calculation describes the first generation from one
source. It leaves out competition, later generations and repeat illness.

### Same expected spread, faster outbreak

Double the contact rate from 0.6 to 1.2 per day and the recovery rate
from 0.25 to 0.50 per day. Keep the contact weights and leave out
introductions. Both models give 2.4 expected attempts per infection.
In this SIS model every waiting time is now half as long on average.
The sequence of events has the same probabilities.

Keep three days between visits. In the visit calculation above, change
the mean infectious period from four days to two. Detection falls
from 64% to 45% under the same testing assumptions. More infections can
start and end between visits. Keep a move that can change the number of
episodes. If test results place tight limits on possible paths, try
conditional sampling. If long gaps leave many possible histories,
compare it with forward replacement. Check how often dates, infection
counts and sources actually change.

### Which contacts matter at the time of infection?

A member of the first household acquires infection. At that moment
one of their three housemates and two people in other households
are infectious. Start with the same 24-person model. Add a rate of
0.008 per day for introductions from outside the roster.

```@raw html
<div class="pg-lab" data-activity="sources"></div>
```

At the initial settings the one infectious housemate accounts for
**86%** of the risk. The two infectious people elsewhere on the roster
together account for **9%**. The outside contribution supplies the rest.
With equal contact weights the three infectious people would contribute
equally. Change the number infectious outside the household and see how
a group can have high support while each individual source has little.

```@example contacts
using Pathogen, DataFrames
states = fill(:S,24)
states[[2,5,6]] .= :I
pop = Population(DataFrame(id=1:24))
infection = SourceRates(0.008, 0.6*PanelStudy.contacts(24,0.7))
m = ILM(pop, SIS(infection, 0.25); initial=states, window=(0.0, 1.0))
h = History(m, [Event(1, 1, :S => :I, 0.5)])
prob = source_probabilities(m,h)[EpisodeID(1,1)]
(inside=prob[EpisodeID(2,0)], elsewhere=prob[EpisodeID(5,0)]+prob[EpisodeID(6,0)],
 imported=prob[nothing])
```

These probabilities condition on the **whole history and the rates**.
For an example using two competing covariates, compare [encounter
counts with total contact time](contacts.md). If dates or rates
are uncertain, average over [matched draws from the fit](estimation.md)
where this acquisition occurred. Also report how often it occurred.

- With **many plausible sources**, averaging their contributions can
  save work. An `ILM` can still answer source questions later if the
  risks decompose and no further information depends on the links.
- With **few possible sources**, consider how infection reached each
  household. If there is no further exposure from other households or
  outside the roster, removing the first infectious member can make
  later cases impossible. Single-person updates may then miss other
  explanations. Compare chains that start with different routes into
  the household.
- A **covariate** is a measured predictor such as household membership.
  A strong geographic or household effect can help narrow the sources.
  If all close neighbours are also relatives, the data may tell you
  little about which effect is responsible. Compare estimates when
  you vary the contact model and the prior information. Faster updates
  alone cannot separate indistinguishable explanations.

## Allow enough work for the roster and follow-up

For an update that selects one hidden person uniformly, doubling the
roster of hidden people halves that person's chance of selection.
With one attempt in each of 100 sweeps and 100 hidden people, about
37 people still have no attempt on average. Grouping the same 100
attempts into four sweeps of 25 leaves about 32 untouched. A single
pass of 100 attempts visits everyone. Other moves, such as a rate draw,
also run once per sweep, so the three schedules have different costs.

```@raw html
<div class="pg-lab" data-activity="coverage"></div>
```

A longer study can contain more visits, more changes of risk and more
episodes per person. A latent period introduces extra dates. Immunity
that wanes allows further episodes. These can all increase the cost of
a path update. For schedules with different costs per sweep, compare
how accurately each estimates the same scientific quantity in a minute.

For a large school, ward or herd, decide whether a zero in a contact
matrix means exposure is impossible or merely unobserved. Only structural
zeros, pairs that can never contribute under the model, can be safely
dropped. [How rates are computed](computation.md) describes sparse
contacts, shared risk factors and reusable calculations.

## Try two schedules on the same records

Use the [panel exercise](../examples/plans/panels.jl) to change the setting.
A **panel** is a group observed at more than one time. Every seventh
person has no scheduled tests and each scheduled visit has a 10% chance
of being missed. Those absences are independent of illness. Specificity
is 99%. At a visit, a person outside the infectious state has a 1%
chance of a positive result. In the SEIRS example that includes people
who are latent or recovered.

At entry we know everyone's state. The fit also fixes contact weights,
test accuracy and rates of progression. The mean infectious period is
four days. In SEIRS the mean latent period is two days and protection
after recovery lasts 35 days on average. Each waiting time has an
exponential distribution. For the two unknown rates we use independent
Gamma priors. In Julia's shape and scale convention these are
`Gamma(1, 0.01)` for outside exposure and `Gamma(2, 0.25)` for contacts.
Their means are 0.01 and 0.5 per day.

```@example contacts
x = PanelStudy.panel()
y = PanelStudy.panel(every=9)
@assert x.history.events == y.history.events
for records in (x.records,y.records)
    println((tested=count(!ismissing,records.data),
             positive=count(isequal(true),records.data)))
end
```

The same simulated outbreak can look quite different on two schedules.
`history` is available to check the simulation. The fit takes only
`records`, including the known starting states. Compare the rate of
potentially transmitting contacts and the chance that person 7 ever
acquired infection.
This person never has a scheduled test.

```julia
using Pathogen
# Skip this line if you already loaded the module above.
include("docs/examples/plans/panels.jl")
x = PanelStudy.panel()
primary = PanelStudy.analyse(x.records)
display(posterior_estimates(primary))

# Controlled comparison of a fixed number of path attempts.
fit, pilot = PanelStudy.compare(x.records)
display(pilot.plan)
display((pilot.plan.strategy, pilot.plan.path_attempts, pilot.plan.estimators))
display(pilot.comparisons)
display(pilot.timing)
display(pilot.moves)
```

A **pilot** is a short comparison on copies of the starting chains.
Here we start at four different pairs of rates. We try forward and
conditional updates, each with either one or six path attempts before
a rate update. Six attempts visit six distinct people from a fresh
shuffle of the 24 paths on every sweep. All candidates use the same
visit records.

There are **two decisions** here. The strategy and number of attempts
determine how the history changes. The **estimator** determines how
you calculate the answer from a saved draw. For person 7 you could
count draws with an acquisition, or average the [chances of acquisition
given the other histories](estimation.md). Either calculation can follow
a forward or a conditional update.
The pilot might have too little information to pick a winner.
If `pilot.ranked` is false, read the warnings and investigate the
traces. In particular, check for chains where person 7 never changes
status. See [how to keep and test a schedule](estimation.md).

To run the controlled comparison separately from the primary fit, pass
its whole plan to `infer`. The short lengths here illustrate the calls.
Warmup is unrecorded.

```julia
using Random
comparison = infer(MersenneTwister(815406), fit, pilot.plan; warmup=100, sweeps=500)
display(posterior_estimates(comparison))
```

### Compare path updates using the same estimator

For the choices of updates in the longer comparison below, start
again with six path attempts per sweep. We count sampled
histories for person 7 with `estimator=:draw`. The first question
asks about `beta`, the rate of potentially transmitting contacts made
by **one infectious person**. Multiply it by the contact weight for
a pair to get that source's contribution to the recipient's rate of
acquiring infection.

```julia
using Pathogen
fit = PanelStudy.initialize(x.records; seed=815401)
questions = (ParameterValue(:beta),
             EverInfected(7; estimator=:draw))
plan = sampling_plan(fit, questions...; strategy=:conditional, path_attempts=6)
iterate!(fit, 100, plan; save_every=0)
iterate!(fit, 500, plan)
display(move_diagnostics(fit))
display(PanelStudy.diagnostics(fit))
```

Use a fresh fit and `strategy=:forward` to compare with forward
replacement. Each chain uses its own random stream set at
initialization. Change the seed in `PanelStudy.initialize` for new
starts. These short runs only check execution. Warmup was never
saved, so the helper drops only the initial state. Use
`PanelStudy.series(fit).contact` to get a matrix of the contact rate
with one column per chain. A flat series leaves the diagnostics
undefined. The tail statistic is also omitted for the binary indicator
of infection. [Read the diagnostic columns](diagnostics.md) before
choosing a longer run.

### Change one assumption

| Try this inside `PanelStudy.panel(...)` | What you are asking |
|:--|:--|
| `contact_ratio=0.85` or `contact_ratio=2.4` | What changes with fewer expected transmission attempts per infectious period? |
| `high_entry=true` | What if half the people already have infection at entry? |
| `every=9, sensitivity=0.70` | What if short episodes often go undetected? |
| `sensitivity=0.70, assumed_sensitivity=0.99` | How would giving too much weight to negative results change this fit? |
| `home=0.7, assumed_home=0.0` | What if we ignored household clustering in the analysis? |
| `outside=0.04` | Could more outside introductions explain the cases? |
| `course=:SEIRS, home=0.7` | Compared with `course=:SIS, home=0.7`, what changes with a latent period and temporary protection after recovery? |
| `course=:SEIRS, home=0.7, days=36` | Compare with 18 days in the row above. What changes with longer follow-up? |
| `n=96, course=:SEIRS, home=0.7` | Compare with 24 people over the same 18 days. How much work does a larger roster require? |

These settings can change the outbreak itself. To compare two fitted
assumptions with identical data, hold the seed and the simulation
settings fixed and change only an `assumed_` argument.

### A comparison where the question changed the choice

Consider two decisions using the same panel. A contact-tracing team wants
to know whether person 7 acquired infection during follow-up.
A transmission study needs the contact rate for the whole population. Person 7 had **no
visits** in these simulations. Redrawing their history from exposure can
work well even when most other histories must explain several tests.

We repeated the exercise above with six randomly selected path updates
per rate draw. Each schedule began with a copy of the same four
starting histories, rates and random streams. The methods then used
random draws in different ways. We timed both methods and limited run
lengths. For 24 people we kept every sweep, between 1,100 and 11,000
per chain. For 96 people we ran 4,400 to 9,600 sweeps per chain and
kept every fourth sweep. We exclude infections present at entry from
the count of new episodes.

Across 50 combinations of setting and outbreak seed, the table counts
how often each schedule cleared an initial [diagnostic check](diagnostics.md).
Here both schedules count sampled histories. The word **conditional**
describes how a history was updated.
An **effective draw** is a way to measure the information in correlated
samples in terms of independent ones. For this check we required the
chain agreement measure R̂ to be at most 1.01, with at least 400 effective
draws in the bulk and tails. Bulk refers to the main body of the
distribution and tails to its extremes.
For the yes-or-no outcome we checked R̂ and bulk effective draws.

| Quantity estimated from the draws | Forward | Conditional | Both |
|:--|--:|--:|--:|
| Did person 7 ever acquire infection? | 46 | 44 | 41 |
| Outside rate | 41 | 49 | 41 |
| Contact rate | 5 | 17 | 5 |
| Fraction infectious at the end | 4 | 29 | 3 |
| Number of new infection episodes | 1 | 8 | 1 |

Look at the individual settings below. Each column uses a different
random seed to generate an outbreak. Rows in a column can share the
same data. Begin with the two three-day schedules where the true test
sensitivity was 70%. Compare the runs that used the correct value
with the runs that assumed a sensitivity of 99%.

```@raw html
<div class="pg-lab" data-activity="panels"></div>
```

**An incorrect model can pass a sampling check.** The conditional
sampler passed the contact-rate check in all four runs that assumed
99% sensitivity and in one of four with the correct value. Within each
pair, the fit assuming 99% used the same observations and ran for more
sweeps under our time limits. We cannot separate those effects from
these counts. Choose test properties from evidence about the test.

In all 41 comparisons where both schedules cleared the check for
person 7, the forward schedule gave more effective draws per second
for that indicator. The median ratio was 1.63. For the contact rate,
the conditional schedule cleared the check more often. Even so, in
the two 96-person simulations **neither** cleared it for this rate.
A decision about total episodes needed much more work in most settings.
Investigate why important quantities disagree before extending a run.

These are repeated comparisons with shared records, including some
deliberately incorrect assumptions about testing or household exposure.
Time budgets varied. The checks describe numerical exploration and
cannot tell us whether the fitted model is appropriate. See the
[study settings and limitations](https://github.com/jangevaare/Pathogen.jl/pull/63)
for seeds, run lengths and the extended runs.

### What changed with more time?

We extended four of these fits for the first simulated outbreak seed.
The first two rows describe the **same 49 new infections** over 18 days.
In the first, 37 of 111 tests were positive. In the second, 11 of
37 were positive. Both the gap between visits and sensitivity changed.
In the last two rows, infection has a latent stage, immunity wanes
and 70% of contact effort is directed to housemates.

The numbers are bulk effective draws per second. Higher is better
when estimating the **same quantity in the same way**. Compare the two
entries in each cell, forward first and conditional second.

| Course and roster | Days between visits | Sensitivity | Contact rate | Any infection for person 7 |
|:--|--:|--:|--:|--:|
| SIS, 24 people | 3 | 94% | 2.94 → 17.15 | 40.17 → 28.72 |
| SIS, 24 people | 9 | 70% | 3.54 → 3.04 | 25.08 → 16.81 |
| SEIRS, 24 people | 3 | 94% | 3.30 → 16.14 | 30.63 → 33.40 |
| SEIRS, 96 people | 3 | 94% | 0.85 → 1.82 | 4.83 → 3.10 |

- **Frequent, informative tests.** Conditional sampling used the
  results to construct histories. In the first row it changed 77%
  of attempted paths, compared with 16% for forward sampling.
  The estimated mean contact rates were close, 0.442 and 0.445 per day.
- **Fewer, less sensitive tests.** Forward sampling changed 49% of
  attempted paths. Conditional sampling changed 92%. The extra work
  did little for the precision of the contact rate at equal cost.
- **One untested person.** In the first row the cheaper forward
  update gave better precision for person 7. In the third row
  the two methods were close, with a small advantage for conditional
  sampling. A pilot on one outcome can miss this distinction.
- **A larger roster.** Both longer runs passed the contact-rate check.
  Even then, the forward chains disagreed about the number of new
  episodes and final prevalence, with R̂ of 1.011 and 1.012. Check
  those estimates separately before using them. The two SEIRS examples
  also differ in entry prevalence (2 of 24 versus 6 of 96), subsequent
  infections and run time. They cannot isolate an effect of roster size.

!!! note "How much uncertainty came from the records?"
    With all event dates known, the central 95% posterior interval for
    the SIS contact rate was 0.35 to 0.66 per day. Using only the
    visits widened it to 0.24 to 0.66 in the first row and 0.23 to
    0.82 in the second. These are the full conditional runs. By
    comparison, the Monte Carlo errors of the two posterior means
    were about 0.0013 and 0.0045 per day. More simulation time reduces
    this last source of error. The dates still have to be inferred.

    The earlier implementation used four chains and six independent
    path selections per rate draw. The current schedule visits six
    distinct people, so the same seeds give different draws. We compared
    prefixes with about 390 to 400 seconds of sampling and extraction
    per schedule for 24 people and 1,162 seconds for 96. We estimated
    prefix times from the measured time per saved draw. We excluded
    setup and warmup. The [run details](https://github.com/jangevaare/Pathogen.jl/pull/63)
    include the seed and revision. These examples illustrate why the
    outcome matters. They give no universal cutoff for population size
    or test frequency.

## What to check before reporting an answer

Keep separate traces for parameters, infection counts, dates, ordering
and sources. A **trace** is a quantity plotted against sweep number.
Check several independent chains. Report uncertainty from the data and
uncertainty due to the finite number of draws separately. If no
explanation fits, revisit surveillance, the roster and the disease
course before adding more updates. See [checking the results](diagnostics.md).
