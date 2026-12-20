# Moving an analysis to Pathogen 0.6

The familiar `Simulation`, `observe`, `MCMC`, `start!` and `iterate!` calls
still work for the four one-pass courses. Rebuild serialized fits and
simulations from the original data and settings. To keep the same likelihood,
retain the observations, bounds, initial states and process conditioning.

```@contents
Pages = ["migration.md"]
Depth = 2
```

## Choose the analysis

| Model and data | Simulation and replay | Inference | Plots and attribution |
| --- | --- | --- | --- |
| SI, SIR, SEI or SEIR with `EventObservations` | One-pass TN-ILM by default. Replay conditions on the first finite event. | Fixed cases, uncertain dates and risks, retained networks. SIR can use Gibbs dates, linked shifts and reversals. | Existing counts, intervals, traces, population and network plots. |
| Same four courses with `ILM` | The same one-pass convention with source rates summed on demand. | Fixed cases, uncertain dates and risks, marginal draws. | Same date and risk summaries. Reconstruct parents from the fit on request. |
| Same four courses with sequence observations | PhyloILM, including trees and sequence simulation. | Fixed cases, dates, parents, risks and substitution parameters. Joint or split parameter steps. | Existing plots, networks and trees. |
| Any graph with total acquisition hazards | `ILM` on a finite window. No pair buffer or network. | Fixed or hidden paths, exact dates and intervals, scalar parameter blocks. | State counts, posterior bands and numeric draws. Source probabilities need a decomposition. |
| Any graph with `SourceRates` for each acquisition | `ILM` or `TNILM`. Decompose risks at each acquisition. | Marginal or joint moves, including path replacement and temporary source draws. | Also episode links and source probabilities. A person network is available where lossless. |
| Same graph with `GeneticData` | `PhyloILM` uses a dated sample table, including repeat samples and unsampled ancestors. | Inference on paths, links, risks and the substitution model. Rebuild the genealogy after edits. | History summaries and a tree for each sampled introduction, or a shared tree given an explicit origin. |

Use `replay(fit, chain, row)` or `replay(fit, draw)` to inspect epidemic,
source, observation, prior and genetic terms. Sum them with `sum`.
Each chain stores `HistoryDraw` values. For one-pass courses the date
columns and sparse network provide the storage. The same `draw.history`,
`draw.sources` and `draw.score` accessors work in either case.

For one-pass fits, `start!(fit, 4)` used to log an error and keep any
successful starts. The same call now adds all four chains or throws
`Pathogen.StartExhausted`. This prevents a summary from silently using
fewer chains than requested. Existing chains stay intact. Check the
bounds, possible sources and rates before increasing `attempts`.

Row one is initialization. With every sweep retained, `burnin=b+1`
discards the first row and `b` warmup sweeps. With `save_every=k` and
`k > 0`, discard `1 + fld(b,k)` rows if the interval stays constant.
For changing intervals check `chain.saved_sweeps`. `save_every=0` retains
the restart state in `chain.current` without adding rows. Keep draws for
retrospective attribution.

## Keep a transmission network, or integrate it out

Use `AbstractILM` for dispatch on all three families. `ILM` now selects
a conventional model with sources integrated out. `TNILM` retains the
transmission network. `PhyloILM` also uses sequence evidence. Older
non-sequence calls without a model tag still select `TNILM`. The long
spellings `TransmissionNetworkILM` and `PhylodynamicILM` remain aliases.

| Earlier call | Version 0.6 | Reason |
| --- | --- | --- |
| `M <: ILM` or `M <: Pathogen.IndividualLevelModel` | `M <: AbstractILM` | Dispatch on the common family. |
| `EpidemicModel(ContinuousTimeILM, …)` in the development version | `EpidemicModel(ILM, …)` | All three models use continuous time. |
| `HistoryWorkspace(model)` | `LikelihoodWorkspace(model)` | The same workspace supports full and incremental replay. Allocate one per chain. |
| `NoTransmission()` | `nothing` | A progression jump has no transmission. An external acquisition has a `Transmission` with source `nothing`. |
| `Occurrence(id, i, name, t)` | `Event(id, i, name, t)` | One jump representation covers presets and custom graphs. |
| `Episode(i, id)`, `EpisodeLink(child, parent)` | `EpisodeID(i, id)`, `Transmission(child, parent)` | Links identify episodes in a single draw. Use `nothing` for an external source. |
| `WholePath()`, `ShiftTime(σ)`, `ExchangePaths()` | `ResamplePath()`, `ShiftEventTime(σ)`, `SwapPaths()` | Distinguish the operations on a trajectory. |
| `RefreshSources()`, `ParameterMove(f)`, `history_step` | `ResampleSources()`, `UpdateParameters(f)`, `apply_move` | Each operation returns a complete state. |

The following alternatives use the same Hagelloch records.

| Task | Existing TN call | Conventional call |
| --- | --- | --- |
| Simulate | `Simulation(pop, states, rf, rp)` | `Simulation(ILM, pop, states, rf, rp)` |
| Supply case dates | `EventObservations{SEIR}(onset, removed)` | `EventObservations{SEIR}(ILM, onset, removed)` |
| Set up inference | `MCMC(obs, ee, pop, rf, priors)` | `MCMC(obs, ee, pop, rf, priors)` |
| Update dates | `iterate!(rng, fit, n, Σ, 1.0; condition_on_network=true, event_batches=10)` | `iterate!(rng, fit, n, Σ, 1.0; event_batches=10)` |
| Average sources | `TransmissionNetworkPosterior(fit; burnin=b+1)` | `source_probabilities(fit; burnin=b+1)` |
| Obtain one network | `chain.transmission_network[k]` | `sample_sources(rng, fit, chain, k)` |

These are opt-in changes. [Hagelloch with marginal inference](../examples/hagelloch/hagelloch_ilm.jl)
keeps the original distance, classroom and household covariates, delay
bounds and risk priors. The notebook's `EventExtents{SEIR}((5.0, 14.0), 3.0, 2.0)`
bounds the latent period and the two reporting delays. Its roster consists
of recorded cases. This example makes no estimate of unrecorded Hagelloch cases.

The one-pass observation generator preserves the simulation's model tag.
A TN fit with `condition_on_network=false` still initializes, refreshes,
scores and saves a network. A conventional fit has no network, no source
terms and no pair-rate cache. Its stored posterior integrates over parents.
Pair covariates supplied in `Population` retain their original memory cost.
The mean person-level network is dense. An individual source draw can
use the decomposed hazards directly. A TN prior requires a TN or phylogenetic fit.

For a fixed-window model that provides only a total hazard, the source
fractions cannot be identified. Use `SourceRates` when they matter. If
there is no other source evidence, the conditional mass of a parent is
its contribution divided by the sum of all eligible contributions including
external pressure. The [enumeration example](../examples/attribution/attribution.jl)
checks both orders and the sum over assignments. Average probabilities
conditional on the target episode existing. Report the occurrence
probability as well. Sample all the links for one retained draw to answer
a question about a cluster. A mean adjacency matrix loses their dependence.

## Choose follow-up separately from surveillance

The one-pass replay conditions on a first jump and scores its identity
with `log(rate / total)`, omitting the wait to that jump. Each later
event contributes its log rate less the integrated hazard since the
preceding event. Replay ends at the last event and a history with no
finite jumps scores zero. A finite `tmax` in a simulation does not
select a new likelihood for these fits. To fit this same convention on
a graph use `conditioning=:legacy` and supply the initial history. The
set of transitions for each person stays fixed. When a person's case
status or number of episodes can change, specify full process follow-up.
Omitting the first waiting time would make the relative probability of
empty paths depend on the time unit.

For the same time-homogeneous hazards, let `H0` be the total hazard
at entry, `H1` the total just after the last jump and `[a, b]` the
process window. For a path with first and last jumps at `u` and `v`,
the fixed-window epidemic log density equals the one-pass score plus
`log(H0) - H0 * (u - a) - H1 * (b - v)`. With no jumps the fixed-window
score is `-H0 * (b - a)`. The conditional source probabilities agree
for identical paths and parameters. The [course tests](https://github.com/jangevaare/Pathogen.jl/blob/bfb801bf3e4f51b19d3f9f74a03b6c2926cd74c8/test/legacy_courses.jl)
check both identities on all four presets.

Existing `observe(rng, sim, onset_delay, removal_delay; force=true)`
truncates onset delays at a known removal. The upper bound is inclusive
for discrete delays. With nonnegative delays, forcing an impossible
report now raises an error. For example, if the delay is always four
days, removal after two days leaves no supported report time. Without
forcing, a late onset can suppress both records. Recorded delays can
run past the simulation stop. `EventExtents` restricts feasible dates and does
not include the delay density, its truncation constant or a probability
of silence. A missing case in this fixed-case workflow cannot become a
new case during inference.

For a removal-only report such as `EventObservations{SIR}([NaN], [5.0])`,
pass `[State_I]` as the starting states if the person was already
infectious. For someone susceptible or exposed at entry, a finite
removal now requires an onset report. Earlier versions could silently
discard the removal. Use fixed-window histories when the onset itself
is unknown and the recorded evidence is a removal.

For the alternative, use `EpidemicModel(..., (start, stop), rates)` and
`VisitSchedule`, `DelayedReports` or `CallbackObservation`. This choice
includes survival before the first jump and after the last, even for a
history with no jumps. Surveillance can start late, stop early or have
gaps. In `DelayedReports`, `force=true` normalizes the delay distribution
before the specified suppression transition and still applies detection
and coverage. A missed visit is ignorable only under the specified
attendance model. See the [surveillance example](surveillance.md) and the
[conditional trajectory guide](trajectories.md) for the fitted laws and moves.

## Changes to states, dates and plotting

| Previous expression or assumption | In 0.6 | Reason |
| --- | --- | --- |
| `DiseaseState(0x01)` or another bit code | `State_S` or `:S`, or a symbol declared in your graph | State names belong to a disease model. No global numeric code is needed. |
| `UInt8(state)` or a bit-mask test | Use `state` as a dictionary key, or `state in graph.infectious` | A model can have any finite number of named states. |
| `convert(Char, state)` | `string(state)` or `graph.labels[state]` | Labels may contain multiple characters. Julia displays an individual symbol with a leading colon. |
| One timestamp for each person and destination in `Events{S}` | Keep `Events{S}` for a one-pass course. For recurrence, use `History(g, initial, window, occurrences)`. | Parallel causes and returns need distinct transition and occurrence identities. |
| Selecting a fixed SEIR color by code | Use the graph's `colors` and `labels` dictionaries, or plot attributes | Named defaults and line styles distinguish states. See [plotting](plotting.md) to assign the same appearance in different studies. |
| `MCMC(obs, ee, pop, rf, priors)` with an initial marker in `obs` | `MCMC(obs, ee, pop, states, rf, priors)` with the known entry states | The default roster starts susceptible. An initial marker must agree with the starting states. |
| `simulate!(sim; tmax=t)` with `t` earlier than the current time | Construct a new `Simulation` to start again | Continuing a process cannot undo past jumps. |

`DiseaseState` and `DiseaseStates` are aliases for `Symbol` and
`Vector{Symbol}`. The four named constants and iteration over the
standard courses remain available. No primitive value, one-hot mask or
numeric conversion is needed. Recreate serialized objects using the new
constructors. Only save/load them across compatible versions.

For compact histories, `-Inf` denotes a stage already reached at entry,
and `NaN` denotes a stage never entered in the recorded course. Initial
stages must form a prefix. Pass explicit starting states for an initially
exposed, infectious or removed person. With the default all-susceptible
start, a report marked `-Inf` is inconsistent. Initially latent people
retain their original exposure and a later onset is not given a new
exposure date. An already infectious person's subsequent removal is
preserved. Initial removed flags now apply to the correct person.

An exact zero latency in `EventExtents{SEI}` or `EventExtents{SEIR}`
makes exposure and onset a single date. The batch proposal shifts them
together, unless onset is pinned or exposure happened before entry. The
two dates enter the shuffle as one item. With several batches, each sweep
now proposes this shared date once even if the original event columns
would have fallen in separate batches. Seeded draws can therefore change.

For a one-pass simulation, `simulate!(sim; tmax=10.0, nmax=50)` stops at
time 10 or at 50 cumulative jumps. Use a larger limit to continue.
A reached limit leaves the state and RNG unchanged. A time before the
current simulation time now raises an error. If the hazard falls to
zero, simulation advances the clock to a finite time limit and stops.

Convert valid compact dates with `History(events, window)`. The window
must contain every finite jump in `(start, stop]`. Compact replay keeps
the column order of transitions and then the roster order within each
column for identical finite dates. This order can matter for transmission
eligibility. The fixed-window model rejects tied jumps. For dates rounded
to a day, use the observation model to express the resulting intervals
when the underlying order is unknown.
`Events{S}(history)` checks whether the course
can represent the jumps. A change of storage alone does not make the
two likelihood conventions equivalent.

## Notebook API review

The existing model calls below remain valid. The examples now share
`docs/Project.toml` and `docs/figures.jl`. Run `julia --project=docs test/examples.jl`
in place of `julia --project=examples examples/check.jl`. Each folder
under `docs/examples/` contains one analysis and its data or helpers. See
[example setup](examples.md) for the kernel and short reruns.

In a notebook under `docs/examples/<name>/`, set
`docs_dir = joinpath(@__DIR__, "..", "..")`. Each notebook now has an
executable section for the 0.6 interface. The four earlier notebooks
keep their original model choices. The tree call below changed how
sampled leaves are selected.

| Earlier call | Version 0.6 | Reason |
| --- | --- | --- |
| `examples/SIS Simulation and Inference/sis_visits.jl` | `docs/examples/sis/sis_visits.jl` | All runnable material for the manual lives under `docs/examples/<name>/`. |
| `joinpath(@__DIR__, "..", "..", "docs")` in early 0.6 notebooks | `joinpath(@__DIR__, "..", "..")` | Find the environment from within the relocated example. |
| `Pkg.activate(joinpath(@__DIR__, ".."))` | `Pkg.activate(docs_dir)` | The shared environment moved out of the example folders. |
| `include(joinpath(@__DIR__, "..", "figures.jl"))` | `include(joinpath(docs_dir, "figures.jl"))` | All seven notebooks share plotting defaults. |
| `include(joinpath(@__DIR__, "..", "slice_risk.jl"))` | `include(joinpath(@__DIR__, "slice_risk.jl"))` | The sampler example now lives next to its notebook. |
| `generate(Tree, events, obs.infection, net)` | `generate(Tree, events, obs, net)` | A report can lack a sequence. Passing the observations plots only the sampled leaves used in the genetic likelihood. The date-vector method still treats every dated person as sampled. |

| Notebook | Calls and behavior retained |
| --- | --- |
| [SIR TN-ILM](../examples/sir/sir.ipynb) | `Simulation(pop, states, rf, rp)`, forced delayed observations, `SIRTimeGibbs(link_rate=1.0, reversals=100)`, adaptation freeze, source and order diagnostics. |
| [SIR PhyloILM](../examples/phylo/phylo.ipynb) | `Simulation(..., JC69(0.5))`, sequence generation and tree construction, `split_parameters=true`, `risk_update`, risk and substitution traces. |
| [Hagelloch](../examples/hagelloch/hagelloch.ipynb) | Pairwise tuples, the SEIR observation constructor, fixed risk covariance, network-conditioned date batches and posterior network plots. |
| [Tomato spotted wilt virus](../examples/tomato/tomato.ipynb) | Bounded observation dates, the existing risk constructors, marginalized date proposals within a TN fit, network and parameter summaries. |

All four continue to use `start!` with a supplied RNG, the single-chain
`iterate!` overload, `summary`, retained event and risk fields, and
`TransmissionNetworkPosterior`. The short reruns use 100 sweeps per chain
to check execution. The embedded results are the original full fits. New cells use the
in-memory chains when you rerun the notebook. Figure styles may differ
on a rerun.

The optimized one-pass `SIRTimeGibbs` schedule requires SIR TNILM,
finite nonnegative delay bounds, constant pair contributions and no
network prior. The same calculation applies on a custom graph with
one acquisition followed by removal, a single infectious state, local
time-independent rates, distinct dates and only hard event windows.
The [move guide](operators.md) explains how to use it with temporary
links and when to use the general moves instead.

With distinct dates and finite report bounds, a one-pass fit can also run
`iterate!(rng, fit, 10, 0.5; extra_moves=(LinkedShift(0.2), ReverseTransmission()))`
after initialization. These moves follow the regular sweep. Set
`event_batches=0` to omit the regular date proposals. An SEIR parent
can still be latent at a child's exposure, so reversals check all incident
links. For tied dates, including zero latency, keep the batch proposals.

In a one-pass PhyloILM, `DA_couple=true` proposes parents together with
acquisition dates. A batch can change one person's parent while leaving
other parents fixed. The acceptance ratio includes the change in support
for the reverse dates, the probabilities of parents left in place and the
sequence likelihood. With `event_batches=0`, this setting keeps dates and
links fixed in the standard sweep. To update sources with fixed dates,
use `DA_couple=false` for a separate source proposal or include a source
move in `extra_moves`.

Use `history_draws(fit, i)` on either kind of fit to inspect a person's
draws. Retain histories and parameters for subsequent attribution.

For the original sequence workflow the tree now omits an
unsampled initial lineage with no sampled descendants. Initial samples and
unsampled ancestors of sampled descendants are retained. Pass `nothing`
in the sequence vector for an observed case without a sequence. The
report still contributes epidemic evidence and creates no sampling leaf.
Each sequence needs a sampling date or an initial sample marker. A
PhyloILM fit needs at least one sequence. Use TN-ILM for reports alone.
An epidemic-only source redraw would generally change the genetic target.

For recurrent infections use [dated samples](genetics.md), with a
stable sample ID and collection date independent of the report date.
The compatible episode is found again after each path edit. Each
host can occupy at most one infection episode at a time. By default,
independent introductions have independent roots. The original
one-pass tree retains the shared origin at the first finite event.

All analyses assume a known roster and fixed initial states. Rates can
depend on the current states and on declared periods. They must be
constant between jumps or declared changes. Progression and observation
cannot depend on the chosen parent. See [conditional trajectories](trajectories.md)
for guided starts, hidden status and sampling restrictions. External
pressure can change by period. It has no autonomous epidemic dynamics.
