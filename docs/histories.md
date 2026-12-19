# Epidemic histories and surveillance

Use a fixed-window model to infer disease paths on a known roster with specified
initial states. The paths can include infections between visits, repeat
infections and infections in people with no observations. Choose `ILM` to
integrate out sources, `TNILM` to retain a source for each acquisition or
`PhyloILM` to fit sources and [dated sequence data](genetics.md). See the
[migration guide](migration.md) for the one-pass interfaces.

## Simulate an SIS process

In SIS, a susceptible person becomes infectious at acquisition and susceptible
again at recovery. This model supplies a total acquisition rate made up of
external pressure and an increment for each other infectious person. Run the
SIS snippets in order in the same session.

```julia
using Pathogen, Random

rng = MersenneTwister(62)
pop = Population(DataFrame(name=["A", "B"]))
graph = DiseaseGraph(:SIS)
initial = [:S, :I]
window = (0.0, 4.0)
p = (spark=0.2, contact=0.4, recovery=0.5, sensitivity=0.85)

acquire(p, pop, i, states, period) =
    p.spark + p.contact * count(j -> j != i && states[j] === :I, eachindex(states))
recover(p, pop, i, states, period) = p.recovery

model = EpidemicModel(ILM, graph, pop, initial, window,
                      (acquire=acquire, recover=recover))
sim = simulate!(rng, Simulation(model, p))
```

Use `DiseaseGraph(SI)`, `DiseaseGraph(SIR)`, `DiseaseGraph(SEI)` and
`DiseaseGraph(SEIR)` for the four one-pass courses, or
`DiseaseGraph(:SIS)`, `DiseaseGraph(:SIRS)` and `DiseaseGraph(:SEIRS)` for
recurrent courses. In a custom graph, name states with local symbols and give
each `Transition(name, from, to)` a unique name, including parallel causes
with the same endpoints. Competing exits, multiple infectious states and
absorbing states share the same history interface. The [nine-state
example](../examples/Disease%20Progression%20and%20Reporting/custom_course.jl)
shows competing severity paths and waning protection.

Give one rate per transition as a scalar, vector in roster order or callback
with the signature above. Rates are finite and nonnegative. They stay constant
between state jumps and declared times. To change contact at day 2, set
`changes=[2.0]` and use `period` to choose the rate. Period 1 starts at
entry, and period 2 applies from day 2 onward. Specify any piecewise
approximation explicitly. These callbacks have no continuous clock or
time-since-entry input. Keep them deterministic and treat their inputs, the
population and the graph as read-only.

`simulate!(sim; nmax=100_000)` sets a computational safety limit on total
jumps and raises an error if the simulation would exceed it. To extend
follow-up, construct a model with the same graph and entry conditions and a
later endpoint, then pass `from=sim` to `simulate!` on the new simulation.
The supplied history and links must have support under the extended model.
The continuation is conditional on that prefix, and the limit counts the
prefix jumps as well.

## Process window and recorded evidence

`History(graph, initial, window, events)` stores the entry states and the
events in `(start, stop]`. The fixed-window process requires distinct event
times across the roster. Compact one-pass conversion without an explicit
window can preserve ties in transition-column and then roster order for legacy
replay. If records are rounded, use time intervals to express that uncertainty.

The default `conditioning=:fixed` scores every realized jump and survival over
all of follow-up, including before the first and after the last jump. An empty
history contributes the negative integrated total exit rate. A realized jump at
zero rate has log density `-Inf`. Choose `conditioning=:legacy` to score
the first jump's identity conditional on a jump and stop the score at the last
jump. That convention requires a supplied history and fixes each person's
transition labels and event count during inference. Use fixed follow-up to
infer whether an episode occurred. Surveillance can start late, end early or
have gaps under either convention.

### Scheduled visits

```julia
schedule = VisitSchedule([(1, 1.0), (2, 2.0), (2, 4.0)];
    sensitivity=(i, time, p) -> p.sensitivity, specificity=0.9,
    missed=[true, false, false])
observed = observe(rng, sim, schedule)
```

For recorded data, pass `MCMC(model, schedule, results; ...)` with a result
per visit in order. Use `true` for positive, `false` for negative and
`missing` for a missed visit. Omit dates outside scheduled coverage. A
Boolean `missed` vector conditions on the known attendance pattern. A scalar
or callback supplies the probability of absence given the person, date and
parameters. Under this law, attendance is independent of the hidden path given
those inputs. A missed visit contributes no test result and can inform parameters
of an attendance model. Each test uses the state after any jump at that time.
Set `positive_states` to the graph states the test targets. The default is
`[:I]`.

### Delayed and recurrent reports

`DelayedReports` selects onset transitions and specifies surveillance windows
by person, a continuous nonnegative reporting delay and a probability of
attempting a report. Detection and delay can depend on the history, onset and
parameters. Use `suppress_on` to block a report from the first subsequent
transition of a specified type. `force=true` conditions the delay on being
shorter than the time to that transition. Detection and coverage still apply.

For one onset at time *u*, detection probability *p*, delay CDF *F* and
uninterrupted coverage from *u* to *T* without suppression, silence has
probability `1 - p * F(T - u)`. With gaps or suppression, only delays that
lead to a recorded report reduce that probability. Each selected onset can
produce one report. The default selects the first qualifying onset per person.
With `recurrent=true`, each qualifying onset can report independently given
the path and parameters. Set `Report(i, t; occurrence=k)` if its qualifying
onset ordinal is known. Without an ordinal, the likelihood sums over one-to-one
matches and includes silence for unmatched onsets. A report earlier than
the next onset has to be assigned by then. This keeps separated episodes
inexpensive. When many matches remain possible, the worst-case cost is
exponential in the number of unlabelled reports for that person.
An entry state alone produces no report. The law assumes no false-positive reports.

If a continuous delay has infinite density at zero, a report exactly at a
known onset can have log density `Inf`. Fitting requires a finite starting
score. For dates rounded to a common day, model the recorded interval
with a callback that integrates the delay probability over that day.

```julia
reports = DelayedReports([:acquire], Dict(1 => [(0.0, 4.0)]);
                         delay=Uniform(0.0, 1.0), detection=0.6, recurrent=true)
law = IndependentObservations(schedule, reports)
recorded = (observed.data, [Report(1, 2.5)])
reported_fit = MCMC(model, law, recorded; parameters=p)
start!(rng, reported_fit; initializer=GuidedStart())
```

The [severity example](../examples/Disease%20Progression%20and%20Reporting/severity_reports.jl)
fits ascertainment when detection and delays vary with severity.

`IndependentObservations` multiplies the channel likelihoods conditional on
the history and parameters. Supply the data as a tuple in law order and count
each measurement once. For dependent channels or state-dependent attendance,
use a joint `CallbackObservation(simulate, score; support=...)`.
Define `simulate(rng, history, parameters)` and
`score(history, data, parameters)` for the same law, including the probability
of silence or missingness where applicable. The score is a normalized log
probability or log density, with `-Inf` for unsupported data. An optional
`support(history, data, parameters)` predicate can express hard constraints.
Use `EventWindow` for exact epidemic dates that the built-in proposals must
satisfy. Observation callbacks receive a copy whose *k*th jump for person *i*
has ID `i + (k-1)*n` for roster size `n`. They receive the history and
parameters independently of the assigned transmission links.

## Fit a mix of known and unknown paths

```julia
fit = MCMC(observed; parameters=p, priors=(sensitivity=Beta(17, 3),))
start!(rng, fit, 4; initializer=GuidedStart())
iterate!(fit, 200; moves=(ConditionalPath(), UpdateParameters()))
draw = last(first(fit.markov_chains).draws)
@assert sum(replay(fit, draw)) ≈ sum(draw.score)
```

Supply fixed and initial values in `parameters` and an independent named
continuous prior for each unknown scalar. Simulated observations carry the
model, observation law and data. Provide parameter values explicitly when
fitting.

All roster members are hidden by default. Use `hidden=[1]` to vary A's path
and supply B's fixed path in the starting history. An empty `hidden` fixes
every path. Use `constraints=[EventWindow(1, :acquire, 1.25)]` to pin A's
first acquisition. `EventWindow(1, :recover, 1.5, 2.5; occurrence=2)`
instead requires a second recovery in that window. Ordinals count transitions
of the specified name. Exact pins require distinct times and a legal path.

```julia
fixed = History(graph, initial, window, [Event(1, 2, :recover, 3.0)])
pinned = MCMC(model; parameters=p, hidden=[1],
              constraints=[EventWindow(1, :acquire, 1.25)])
start!(rng, pinned; history=fixed, initializer=GuidedStart())
iterate!(rng, pinned, 20)
```

With `GuidedStart()`, a supplied history specifies only the fixed people.
Their paths must agree across chains. With the default `initializer=:auto`,
a hidden exact pin selects guided initialization when no history is supplied.
Otherwise the default validates a supplied complete history or searches by
forward simulation. Use guided initialization explicitly for fixed people plus
hidden pins, or for rare observations. The default move with hidden exact pins
is `ConditionalPath()`, which can change the rest of a pinned path. See the
[trajectory guide](trajectories.md) for guided search, pins and conditional
updates.

A finite `MCMC(...; nmax=k)` truncates the fitted target at `k` jumps per
hidden person, including progression and recovery. Fixed paths are exempt.
Proposals outside this bound are rejected. A `ConditionalPath(max_grid=...)`
limit instead caps the computation for one update and raises an error when
exceeded. It leaves the fitted target unchanged.

## Read a draw and attribute infection

`events_for(history, i)` and `acquisitions(history, i)` list a person's
jumps and acquisitions. `state_at(history, i, t; side=:left)` queries the
state just before time `t`. The default state query includes any jump at
`t`. `retime(history, id, t)` validates the new history and preserves the
event ID. IDs are editing handles local to one history.

In a custom graph, mark the start of an infection with
`Transition(name, from, to; acquisition=true)`. In SEIR this is exposure.
The `infectious` states determine when a person can become someone else's
source. The `episode_states` determine when a person occupies an episode and
can include noninfectious states. By default these include acquisition
destinations, infectious states and their precursors reached by tracing
backward without crossing an acquisition. Someone latent at entry has an
entry episode under the standard SEIR graph. Someone recovered at entry has
none under that graph. Customize `episode_states` when a later state should
still belong to an episode.

## Choose how to compute rates

Use the representation that matches the model. A pair with a small positive
rate can become the only possible source after a date change.

| Rates supplied to `EpidemicModel` | What Pathogen evaluates and stores |
| --- | --- |
| Individual total | `ILM` uses one exit rate per applicable transition and person. It needs no distances, pair buffer or source draws. Attribution requires additional information. |
| `SourceRates(external, pair)` with a function | Compute pairs on demand. A full evaluation can visit all eligible sources for every susceptible person. |
| `SourceRates(external, pair; candidates=lists)` | Store lists of potential sources and index their possible recipients. Use this when the omitted pairs are always zero. |
| A sparse matrix as `pair` | Read the stored entries of each recipient's column. A dense matrix can be faster when almost everyone can contribute. |
| `FactorizedRates(recipient, source)` as `pair` | Pool active weights for a full product. At each jump, update the pools for constant or vector factors in the normal numerical range with disjoint donor and recipient states. Self-transmission is excluded even when infectious people can acquire another infection. |
| A dense matrix as `pair` or precomputed pair covariates | Pay for setup once. Each dense matrix has one entry per ordered pair, even with a network-free fit. |

In a pair callback, capture a concrete covariate vector outside the inner
loop when possible. For a column named `x`, capture `x = pop.risks[!, :x]` once
and refer to `x[i]` and `x[j]` when computing the rate. Use distinct names
for the full array and a single entry. Assigning to `x` inside a nested
function can overwrite the captured variable on each call.

For attribution, supply `SourceRates` for every acquisition. A different
person can contribute while infectious just before the acquisition and with a
positive pair rate. Use `pair[j, i]` or a callback
`pair(p, pop, i, j, states, period)` for source `j` and recipient `i`.
To restrict pairs, include every potentially positive source in
`candidates[i]` across all histories and periods. `FactorizedRates` handles
products of recipient and source terms. This decomposition reproduces the
total hazard in the SIS example.

```julia
external(p, pop, i, states, period) = p.spark
infectivity(p, pop, j, states, period) = p.contact
parts = (acquire=SourceRates(LocalRate(external),
                            FactorizedRates(1.0, LocalRate(infectivity))),
         recover=LocalRate(recover))
marginal = EpidemicModel(ILM, graph, pop, initial, window, parts)
joint = EpidemicModel(TNILM, graph, pop, initial, window, parts)
links = sample_sources(rng, marginal, draw.history, draw.parameters)

score = replay(marginal, draw.history, draw.parameters)
@assert score.epidemic ≈ replay(joint, draw.history, draw.parameters; sources=links).epidemic
@assert score.epidemic ≈ replay(marginal, draw.history, draw.parameters; incremental=true).epidemic
```

With epidemic evidence alone, divide each origin's rate by the total
acquisition rate to get its conditional source probability. Retaining sources
adds the log of those probabilities to the epidemic score. Summing over the
assignments recovers the marginal density where the weights normalize.
`TNPrior` multiplies each origin's rate by its weight before normalization.
If every positive-rate origin has zero weight, the acquisition has no allowed
source. Simulation retries histories under this restriction. Fitting retains the
epidemic density and uses the restriction as evidence. A sampling design that
selects outbreaks by their networks needs its own likelihood.

A `Transmission` joins a child `EpisodeID(person, acquisition_id)` to a
source episode or `nothing` for external pressure. Acquisition ID zero
identifies an entry episode. A sequence of links such as A₁ → B₁ → A₂ can occur
in a recurrent model. `TransmissionNetwork(history, links)` gives a
person-level view when each person has at most one episode, including entry.
Supply its `initial` flags explicitly when custom entry states need them.

Reuse the visits and parameter priors to fit the model with retained links.

```julia
tn_fit = MCMC(joint, schedule, observed.data;
              parameters=p, priors=(sensitivity=Beta(17, 3),))
start!(rng, tn_fit; history=draw.history, parameters=(sensitivity=draw.parameters.sensitivity,))
iterate!(rng, tn_fit, 25)
attribution = source_probabilities(tn_fit, 1; episode=1)
```

The summary gives an occurrence probability and the source probabilities
conditional on occurrence. Use `episode=2` to ask about the second acquisition
during follow-up. Source episodes are grouped by person and
acquisition order, with zero for entry. For a cluster or transmission chain,
evaluate the links together within each draw with its own parameters. In a
genetic fit, use the retained links because sequence evidence couples the
assignments. A total hazard alone provides no source fractions.

## Check what the chains learned

A `HistoryScore` contains epidemic, source, observation, prior and genetic
log terms. Their sum is the log density up to normalization. Proposal terms
belong to the move's acceptance calculation. `replay(fit, draw)` independently
rebuilds the score using the fit's data and fixed parameters and the draw's
estimated values. Full replay recomputes the rates at every jump.
`incremental=true` allows updates of affected rates for constants, arrays
and callbacks declared with `LocalRate`. An individual `LocalRate` can read
`states[i]`, and a pair `LocalRate` can also read `states[j]`. Keep callbacks
that read other people as plain functions so the general replay is used.

Starting a chain checks the full history in a fresh workspace. A chain with
local updates to hidden paths also repeats this check every 256 sweeps to
limit accumulated rounding error. For at least 128 people and 64 jumps with
only numerical inputs, including formulas built from arrays and numbers,
these checks use a fresh event table. Callbacks receive the direct check.
A fixed history needs no periodic reset because parameter updates compute
absolute scores. The default `replay` always uses the direct calculation.

For local rates, a proposed path is compared with the accepted path over
the union of their event times. A change in one person's infectious period
affects everyone exposed to them, even if that person caused no recorded
infection. Between edits, a jump shared by both paths updates the difference
in pair contributions. Changes of rate period refresh the affected hazards.
For legacy conditioning, interior edits can reuse the initial total rate
when the first and last times stay fixed. Changing either endpoint or
editing a history with column-ordered ties triggers a fresh calculation.
Source probabilities and genealogies are checked separately. A long edit
can cost more than replaying the proposed history from the start.

`summary(fit; time=4.0, burnin=51)` reports acquisition and infectious
probabilities, mean counts and mean first acquisition dates conditional on
occurrence. Entry episodes are excluded from counts of acquisitions during
follow-up. `history_draws(fit, i; burnin=51)` gives one row per retained draw.
Its `first_time` is `missing` when an acquisition did not occur. With Plots.jl,
`plot(fit, :I, 0:0.1:4; burnin=51)` shows pointwise posterior bands.

Each chain saves its starting state as row one. At the default save interval,
`burnin=k+1` drops this row and `k` warmup sweeps. Check several dispersed
chains on occurrence, event counts, dates and any source or order probabilities
reported. A single-person update can mix poorly if supported histories require
several people to change together. The [move guide](operators.md) explains
how to combine updates, and the [examples guide](examples.md#compare-fits)
covers diagnostics.

These inferences depend on the specified roster, initial states, graph, rates
and surveillance law. A negative test can follow a cleared infection, and
silence can reflect limited detection or coverage. Inference is limited to roster members and the specified follow-up. Entry
infections have no inferred acquisition date, and mechanisms absent from
the likelihood cannot be estimated.
