# Fixed-window epidemic histories

Use a history model when people can pass through a disease state more than
once, or when a visit tells you only something about their status on that
day. Start with a known roster, initial states and a process window.
Choose `ContinuousTimeILM` to fit risks and histories with sources integrated
out. Choose `TNILM` to keep an assignment for every acquisition. The
[migration guide](migration.md) compares these fits with one-pass TN-ILM
and PhyloILM workflows.

## Set up and observe an SIS process

In SIS, an acquisition makes a susceptible person infectious and recovery
makes that person susceptible again. `DiseaseGraph(:SIS)` defines
the `:acquire` and `:recover` transitions. Each acquisition has an
external rate plus an increment for each other person who is infectious.
The model below supplies that total directly. Run the snippets in order
from a Julia session using the Pathogen project.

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

model = EpidemicModel(ContinuousTimeILM, graph, pop, initial, window,
                      (acquire=acquire, recover=recover))
sim = simulate!(rng, Simulation(model, p))
```

The process runs from day 0 to day 4, including between visits. A
`History` stores the initial states and the timed transitions in
`(start, stop]`. The graph supplies legal transitions, and each can
have its own rate. Use `DiseaseGraph(SI)`, `DiseaseGraph(SIR)`,
`DiseaseGraph(SEI)`, `DiseaseGraph(SEIR)` or `DiseaseGraph(:SIRS)`
for other presets. To build a custom course, give the graph local symbol
names and uniquely named `Transition`s. Use separate names even when
two transitions have the same endpoints. Competing exits, absorbing
states and returns to earlier states work with the same history API.
The [nine-state example](../examples/Disease%20Progression%20and%20Reporting/custom_course.jl) defines two
acquisition causes with the same endpoints, competing severity branches,
waning protection and a discharge state with no outgoing transitions.

One rate per transition can be a number, a vector in roster order or
a function with the signature shown above. Rates must be finite,
nonnegative and constant between changes in state and declared clock
times. For a known change in contact on day 2, set `changes=[2.0]`
and use `period` to choose the rate. Period 1 starts at day 0 and
period 2 starts at day 2. Rate callbacks receive the current states
and must be deterministic and read-only. They cannot express a
continuously varying hazard or dependence on unrecorded time since
entry to a state. A piecewise approximation must be specified explicitly.
Treat graph definitions, population columns, parameters and the state
vector passed to a callback as read-only. The model must define valid
rates and observation probabilities throughout the support of its priors.

```julia
schedule = VisitSchedule([(1, 1.0), (2, 2.0), (2, 4.0)];
    sensitivity=(i, time, p) -> p.sensitivity, specificity=0.9,
    missed=[true, false, false])
observed = observe(rng, sim, schedule)
display(observed.data)
```

The returned observations contain the model, law and generated data.
In a fit to recorded tests, pass `MCMC(model, schedule, results; ...)`
with one result per scheduled visit. Use `true` for positive, `false`
for negative and `missing` for missed. Omit visits that were never in
scope. The Boolean `missed` vector conditions on known attendance and
assumes it is ignorable for disease inference. If attendance probabilities
are modeled, results can also inform those parameters. Visits use the
state just after any jump at the visit time. `positive_states` defaults
to `[:I]` and can name any set of states in your graph.

Surveillance can cover only part of the process window. With
`DelayedReports` you can give different people different coverage
intervals, vary detection by severity and allow a delay between
onset and reporting. For onset at time *u*, detection probability *π*,
delay CDF *F* and uninterrupted coverage from *u* to *T* without
suppression, the probability of silence is `1 - π * F(T - u)`.
With a gap, late entry or suppression, integrate over the delay times
that would actually have been recorded. The built-in law considers the
first selected onset per person and permits at most one report.
`force=true` conditions the delay on occurring before any applicable
suppression transition. Detection and coverage still determine whether
a report is seen. The [severity example](../examples/Disease%20Progression%20and%20Reporting/severity_reports.jl)
shows how to simulate reports and estimate an ascertainment parameter.

For suppression at time *v*, the attempted report has density
`π * f(t-u)` over covered times before *v*. With forcing, divide this
density by `F(v-u)`. In either case the probability of no recorded report
is one minus the integral over those covered times. A person with an
unrecorded onset can therefore contribute information through silence.
Someone outside surveillance contributes a factor of one. If no selected
onset occurred, a recorded report is impossible under this law.

Use `CallbackObservation(simulate, score; support=...)` for another
surveillance design. Supply `simulate(rng, history, parameters)` and
`score(history, data, parameters)` for the same law. The score should
be the conditional log probability or log density of the recorded data,
including silence or missingness where the law models them. An optional
predicate `support(history, data, parameters)` can impose hard constraints.
For continuous report times, a normalized density can exceed one and
its log can be positive.

The raw IDs of jumps in a stored history are handles for editing and
linking episodes. They do not enter the statistical model. All callback
arguments in `CallbackObservation` and `DelayedReports` use a consistent
copy where jump number `k` of person `i` has ID `i + (k-1)*n`. Use this
convention if observation data refer to individual jumps. A whole-path
replacement can reuse IDs from the discarded path.

## Fit unknown paths

`parameters` supplies fixed values and starting values. Give each
unknown scalar its own named continuous prior with `priors`. Rate and
observation callbacks receive the same parameter tuple, so prior names
can refer to either part of the model. Supply the parameter values
explicitly for both simulated and recorded observations.

```julia
fit = MCMC(observed; parameters=p, priors=(sensitivity=Beta(17, 3),))
start!(rng, fit, 4)
iterate!(fit, 200)
display(summary(fit; time=4.0, burnin=51))
```

All paths are eligible for replacement by default. Use `hidden=[1]`
and pass a supported complete `history` to `start!` if the other
person's path is known and fixed. Use `hidden=[]` to estimate parameters
with every path fixed. When all paths are unknown, `start!` can simulate
until it finds a supported history. Supply a feasible history yourself
when the surveillance constraints make this search difficult. For dispersed
starts, vary the paths of hidden individuals and the parameters with priors.
Every chain must have identical transitions and dates for fixed individuals.
The roster and initial states are fixed. Counts of acquisitions during follow-up
start at zero for every person. Call `iterate!` again to continue the
same chains. For distributed starts and sweeps, load Pathogen and
any named callbacks on each worker and pass `distributed=true`.

`WholePath()` selects uniformly from the fixed set of hidden roster
indices and simulates the selected person's whole path while holding
the other paths fixed. Think of those paths as a time-varying environment
for this proposal. The forward and reverse densities include the
selected person's jump rates and waiting times through the process end.
The person-selection probabilities cancel. The proposal uses ordered
jump times and discrete transition names, so there is no
change-of-variables Jacobian. The Metropolis correction accounts for
surveillance and for the change in the rest of the roster's risk,
including survival for people with no events. This step can propose
an empty path as well as a path with repeated episodes. Both paths
need positive proposal density in their respective directions, and the
new path needs posterior support. Very restrictive evidence or strong
interactions can make single-person changes mix slowly. Exact event-time
constraints need a proposal that satisfies the constraints, since a
simulated continuous time hits a specified instant with probability zero.
Hard constraints can also make the chain reducible. For example, if two
final states must be equal, single-person changes cannot connect the
both-susceptible and both-infectious possibilities. Such evidence needs a
joint update with suitable support. The built-in proposal uses the
unconditional forward process for one subject. More specialized methods
can use observations in the proposal itself, as in
[Fintzi et al.](https://doi.org/10.1080/10618600.2017.1328365).

`simulate!(sim; nmax=...)` uses a safety limit on total jumps and raises
an error if follow-up cannot be completed. The optional `MCMC(...; nmax=k)`
has a different meaning. It restricts the target to at most `k` jumps
per hidden person, including progression and recovery. A proposal that
exceeds this bound is rejected immediately, without retrying until it
fits. The default is `typemax(Int)`. There is no bound on fixed paths.

The default `ParameterMove()` proposes from the supplied priors and
corrects for the likelihood. You can replace the parameter transition
with `iterate!(fit, n; risk_update=update)` where
`update(rng, logdensity, current)` returns a parameter vector in prior
key order. That step must preserve the conditional target supplied by
`logdensity`. `ShiftTime(width)` can supplement whole-path proposals
through `moves=(WholePath(), ShiftTime(width), ParameterMove())`.
It moves an existing event, preserves event identities and within-person
order, and rejects edits outside the target support. In a TN fit a
shift also has to keep the retained links valid. Whole-path and parameter
steps evaluate proposed changes with sources integrated out, then draw
assignments conditional on the resulting path and parameter values.

`ExchangePaths()` chooses two hidden people independently and uniformly.
For matching initial states it can exchange entire trajectories. It is
useful when the dates are known but their order by person is uncertain.
The [source and order example](../examples/Source%20Attribution/attribution.jl) enumerates the
target and compares both fits on this restricted space.
`RefreshSources()` redraws a joint chain's links. In a decomposable
conventional fit, `WithSources(ShiftTime(width))` temporarily samples links,
applies a time shift with that joint target, then discards the links.

A custom `history_step(rng, move, problem, draw, workspace)` must leave
the intended distribution invariant and return a complete, supported
`HistoryDraw`. Keep the model and accepted draw read-only. Scratch storage
is private to a chain. A collapsed transition in a joint chain must restore
conditional sources before any subsequent move or saved draw uses them.
Reordering such steps can change the stationary distribution. See
[van Dyk and Jiao](https://doi.org/10.1080/10618600.2014.930041).

Fixed-window history models take a known roster and fixed initial
states. A progression or reporting law that depends on the assigned
source would require a different joint likelihood and sampler. Use the
established one-pass PhyloILM interface for sequence inference.

## Read and check the scores

Each draw has a `HistoryScore` with epidemic, source, observation,
prior and genetic fields. Its sum is the log density of the target up
to the posterior normalizing constant. The epidemic term adds the log
rate of every realized transition and subtracts the integrated sum of
the hazards of all possible jumps over the whole process window. That
includes waiting before the first jump and after the last. An empty
history contributes just the integrated survival term with its minus
sign. A period with zero hazard simply contributes zero. A jump at a
time with zero rate has log density `-Inf`.

The observation term is conditional on the complete history. The
parameter prior term is the sum of the individual log prior densities.
A conventional ILM has a zero source term, and fixed-window models
have a zero genetic term. Proposal probabilities are used in the
acceptance calculation and are absent from the saved score. Rerun
the same target calculation with a fresh replay. Both `replay(fit, draw)`
and `sample_sources(rng, fit, draw)` use the fixed parameters of `fit`
and read the estimated parameters from `draw` by prior name. To supply
different fixed values explicitly, use `replay(model, history, parameters)`
with the desired observation law, data, priors and links.

```julia
draw = last(first(fit.markov_chains).draws)
@assert sum(replay(fit, draw)) ≈ sum(draw.score)
```

## Work with episodes and transmission links

An event has a roster index, a named transition, a time and an occurrence
ID unique within its history. In a source-aware graph, mark each transition
that begins a new episode with `acquisition=true`. For SEIR that is the
transition into the exposed state. Infectiousness starts later, when the
person enters a state listed in the graph's `infectious` set. A potential
source must be a different person, in an infectious state just before the
acquisition, with a positive pair contribution. A pair rate can restrict
eligibility further. At a declared rate change, the new period applies
at that instant.

`events_for(history, i)` and `acquisitions(history, i)` iterate
through one person's jumps or acquisitions. `state_at(history, i, t)`
queries the state at time `t`. Pass `side=:left` for the state before
a jump. A history sorts its events by time and rejects ties anywhere
in the roster, illegal transitions and times outside the process
window. `retime(history, id, t)` validates a proposed new time and
keeps the occurrence ID. With Plots.jl, `plot(history)` shows the
number of people in each state over time. To show pointwise count
intervals for the pooled posterior, supply a time grid within follow-up.
For the fit above, use `plot(fit, :I, 0:0.1:4; burnin=51, credibleinterval=0.95)`
or omit `:I` to show all states. Bands use the quantiles at each grid
point. They are not simultaneous intervals for an entire trajectory.

To recover sources, supply a decomposition for every acquisition
transition. Here a factorized pair rate reproduces the total hazard in
the SIS model above. `FactorizedRates` multiplies a recipient term by a
source term.

```julia
external(p, pop, i, states, period) = p.spark
infectivity(p, pop, j, states, period) = p.contact
parts = (acquire=SourceRates(external, FactorizedRates(1.0, infectivity)),
         recover=recover)
marginal = EpidemicModel(ContinuousTimeILM, graph, pop, initial, window, parts)
joint = EpidemicModel(TNILM, graph, pop, initial, window, parts)

sources = sample_sources(rng, marginal, draw.history, draw.parameters)
marginal_score = replay(marginal, draw.history, draw.parameters)
joint_score = replay(joint, draw.history, draw.parameters; sources=sources)
@assert marginal_score.epidemic ≈ joint_score.epidemic
@assert replay(model, draw.history, draw.parameters).epidemic ≈ marginal_score.epidemic
```

The joint score adds the sum of the log conditional source probabilities.
With no additional source evidence, each probability is its external or
eligible pair rate divided by the total acquisition rate. Those
probabilities sum to one per acquisition, so summing the joint densities
over assignments recovers the marginal density. A `TNPrior` multiplies
source rates by its weights before this normalization. Zero weight
excludes that source. If all weights on positive-rate sources are zero,
the acquisition has no supported assignment. A joint replay with
unsupported links scores `-Inf` in the source term.
TN simulation retries unsupported paths up to `attempts` and therefore
conditions on this support for the supplied parameter values. Fitting
treats the support constraint as source evidence and retains the epidemic
density. It does not correct for a sampling design that excluded
outbreaks according to the network.

For reproducible draws, `sample_sources` considers external pressure
first, followed by the supplied candidate list, or by the roster in
index order when all pairs are considered. Renumbering the occurrences
preserves this order. Reordering candidates can change the parents
selected from the same random stream while preserving their probabilities.

Fit `marginal` to integrate out sources or `joint` to keep them with
each draw. The same visit results and priors can be used either way.

```julia
tn_fit = MCMC(joint, schedule, observed.data;
              parameters=p, priors=(sensitivity=Beta(17, 3),))
start!(rng, tn_fit; history=draw.history)
iterate!(tn_fit, 200)
display(source_probabilities(tn_fit, 1; burnin=51))
```

For this decomposable fit,
`source_probabilities(tn_fit, i; episode=1)` reports the probability that
person `i` has a first acquisition and the mean source probabilities
among the histories in which it occurs. If it is absent from every
retained history, the conditional probabilities are `missing`. Source
episodes are grouped by order of acquisition within each person. Pass
`episode=2` to ask about a second acquisition. For this query, replay
tracks earlier jumps and evaluates the source rates only at the second
acquisition of person `i`. A fit that supplies only
total hazards has no conditional source probabilities unless you can
provide a compatible decomposition, as above.

`sample_sources` gives one edge list from one complete history and its
matched parameters. Each `EpisodeLink` has a child `Episode` and a
source `Episode` or `nothing` for external pressure. An episode key is
the pair of person and acquisition occurrence ID. ID zero identifies
an episode acquired before the process window, including an initial
exposed state that becomes infectious later. Mark transitions that
start new episodes so Pathogen can identify their sources later on.
Occurrence IDs are local to a history. A's first episode can infect B,
then B can infect A on her second episode. Pathogen keeps the edge list
in ordinary Julia vectors. Convert the episode keys and `source → child`
edges to a graph with Graphs.jl for component or degree analysis. Keep one
sampled network per draw for whole-cluster questions. Aggregating edges
by person discards which episode transmitted.

```julia
edges = [(link.source, link.child) for link in sources if link.source !== nothing]
outdegree = Dict{Episode,Int}()
for (parent, child) in edges
    outdegree[parent] = get(outdegree, parent, 0) + 1
end
```

This counts transmissions per parent episode. No graph library is needed.
`A₁ → B₁ → A₂` is a valid chain of three episodes. To estimate its
probability, check for both links within each sampled network. With
conditionally independent assignments, you can also multiply the two
conditional probabilities within each draw and average those products.
Draws missing a required episode contribute zero to the probability of
the whole chain. See the [recurrent source comparison](../benchmark/recurrent_sources.jl).

`TransmissionNetwork(history, links)` gives a Boolean person-level view
only when a person has at most one episode, counting initial episodes.
For a custom graph with latent cases at entry, supply the `initial`
Boolean flags explicitly. The default flags cover initial infectious
states for custom graphs and all initial nonsusceptible states for the
one-pass presets.

## Choose how to calculate risks

- Supply a total rate directly for a conventional ILM when it is
  convenient to calculate from covariates or group counts. There is
  no required pair-rate array and no source draw.
- Use a matrix with entry `pair[j, i]` when rates for all pairs are
  already available. To avoid storing the matrix, supply a callback
  `pair(p, pop, i, j, states, period)` for the rate from `j` to `i`.
  Evaluating pairs on demand can still cost quadratic time.
- Supply `candidates[i]` via `SourceRates(...; candidates=...)` when
  some pair rates are structurally zero. Include every pair that
  can contribute on any supported history or period. A proposed
  history may make someone infectious earlier, later or at all.
  Dropping a small positive rate changes the model.
- Use `FactorizedRates(recipient, source)` when the pair term is a
  product. The unrestricted factorization can reuse the sum of source
  terms over infectious people. Explicit source attribution still has
  to consider the individual contributions. See the
  [replay and storage measurements](../benchmark/history.md).

## Check what the chains learned

`summary(fit; time=t)` reports the probability of at least one
acquisition by `t`, the probability of being infectious at `t`,
mean event and episode counts and the mean first acquisition time
among draws with an acquisition. For SIS, a person can recover and
test negative after an acquisition. In `history_draws(fit, i; time=t)`,
`first_time` is missing when there was no acquisition. Use
`skipmissing` for a conditional date summary and retain the
`acquired` indicator for the occurrence probability.

Each chain saves its starting history as the first row. Set
`burnin=k+1` to remove initialization and `k` warmup sweeps.
Use several dispersed supported starts and inspect traces by chain
for risks, occurrence, event counts and dates conditional on occurrence.
When order or attribution matters, track indicators for event order and
source or estimate the source probabilities per draw. Compare
rank-normalized split R̂, bulk and tail effective sample sizes, and
Monte Carlo standard errors on the quantities you report. For example,
convert an occurrence indicator to an iterations-by-chains matrix for
diagnostics with MCMCDiagnosticTools.jl.

```julia
rows = history_draws(fit, 1; burnin=51)
acquired = hcat([Float64.(chain.acquired) for chain in groupby(rows, :chain)]...)
```

The short run above checks the workflow. For a full recurrent example,
including an exact one-person SIS calculation and a sensitivity check
in the interacting population, see the [visit script](../examples/SIS%20Simulation%20and%20Inference/sis_visits.jl).
The [notebook guide](examples.md#compare-fits) covers diagnostics
and the difference between a posterior interval and Monte Carlo error.

### Repeating an analysis

Record Julia and package versions along with seeds. A seed alone does not
fix the random stream across Julia versions. Retain the visit schedule,
results, known paths and initial states to compare inference on the same
data. The [validation script](../benchmark/validation.jl) fixes these
inputs. In the [SIS example](examples.md) you can also pass
`data_rng=StableRNG(618)` to generate the data with StableRNGs.jl.

For one serial chain, pass the same RNG object to each call to
`iterate!(rng, fit, n)` to keep control of that stream. For multiple
chains, `start!` seeds a separate `MersenneTwister` for each chain.
Moving a chain to a worker keeps its stream. Compare estimates across
Julia versions using exact results and Monte Carlo errors, since even
a stable RNG cannot fix changes in the sampling algorithm.
