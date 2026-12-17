# Moving an analysis to Pathogen 0.6

The familiar `Simulation`, `observe`, `MCMC`, `start!` and `iterate!` calls
still work for the four one-pass courses. Rebuild serialized fits and
simulations from the original data and settings. To keep the same likelihood,
retain the observations, bounds, initial states and process conditioning.

## Choose the analysis

| Model and data | Simulation and replay | Inference | Plots and attribution |
| --- | --- | --- | --- |
| SI, SIR, SEI or SEIR with `EventObservations` | One-pass TN-ILM by default. Replay conditions on the first finite event. | Fixed cases, uncertain dates and risks, retained networks. SIR can use Gibbs dates, linked shifts and reversals. | Existing counts, intervals, traces, population and network plots. |
| Same four courses with `ILM` | The same one-pass convention with source rates summed on demand. | Fixed cases, uncertain dates and risks, marginal draws. | Same date and risk summaries. Reconstruct parents from the fit on request. |
| Same four courses with sequence observations | PhyloILM, including trees and sequence simulation. | Fixed cases, dates, parents, risks and substitution parameters. Joint or split parameter steps. | Existing plots, networks and trees. |
| A `DiseaseGraph` with total rates | `ILM` over a fixed process window, including its endpoints. | Unknown paths on a known roster, or fixed paths. Continuous scalar parameters with independent priors. | History curves, posterior count bands and named numeric draws. Attribution requires a decomposition. |
| A `DiseaseGraph` with `SourceRates` for all acquisitions | Same fixed window. Choose conventional or TN-ILM explicitly. | Marginal or joint steps, including whole-person path replacement. | The same history plots plus source probabilities and episode edge lists. Person networks only where lossless. |

Use `replay(fit, chain, row)` for the compact courses and
`replay(fit, draw)` for fixed-window histories. Both expose epidemic,
source, observation, prior and genetic terms. Sum them with `sum`.
Row one is the starting point. After `b` warmup sweeps, use
`burnin=b+1` to start summaries at row `b+2`.

## Keep a transmission network, or integrate it out

Use `AbstractILM` for dispatch on all three families. `ILM` now selects
a conventional model with sources integrated out. `TNILM` retains the
transmission network. `PhyloILM` also uses sequence evidence. Older
non-sequence calls without a model tag still select `TNILM`. The long
spellings `TransmissionNetworkILM` and `PhylodynamicILM` remain aliases.

| Earlier call | Version 0.6 | Reason |
| --- | --- | --- |
| `M <: ILM` | `M <: AbstractILM` | Dispatch on the common family. |
| `EpidemicModel(ContinuousTimeILM, …)` in the development version | `EpidemicModel(ILM, …)` | All three models use continuous time. |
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

These are opt-in changes. [Hagelloch with marginal inference](../examples/1861%20Hagelloch%20Measles/hagelloch_ilm.jl)
keeps the original distance, classroom and household covariates, delay
bounds and risk priors. The notebook's `EventExtents{SEIR}((5.0, 14.0), 3.0, 2.0)`
bounds the latent period and the two reporting delays. Its roster consists
of recorded cases. This example makes no estimate of unrecorded Hagelloch cases.

The one-pass observation generator preserves the simulation's model tag.
A TN fit with `condition_on_network=false` still initializes, refreshes,
scores and saves a network. A conventional fit has no network, no source
terms and no pair-rate cache. Its stored posterior integrates over parents.
Pair covariates supplied in `Population` retain their original memory cost.
Reconstruction for the compact courses allocates dense pairwise scratch
when requested. A TN prior requires a TN or phylogenetic fit.

For a fixed-window model that provides only a total hazard, the source
fractions cannot be identified. Use `SourceRates` when they matter. If
there is no other source evidence, the conditional mass of a parent is
its contribution divided by the sum of all eligible contributions including
external pressure. The [enumeration example](../examples/Source%20Attribution/attribution.jl)
checks both orders and the sum over assignments. Average probabilities
conditional on the target episode existing. Report the occurrence
probability as well. Sample all the links for one retained draw to answer
a question about a cluster. A mean adjacency matrix loses their dependence.

## Distinguish the two observation conventions

The one-pass replay conditions on a first jump and scores its identity
with `log(rate / total)`, omitting the wait to that jump. Each later
event contributes its log rate less the integrated hazard since the
preceding event. Replay ends at the last event and a history with no
finite jumps scores zero. A finite `tmax` in a simulation does not
select a new likelihood for these fits.

For the same time-homogeneous hazards, let `H0` be the total hazard
at entry, `H1` the total just after the last jump and `[a, b]` the
process window. For a path with first and last jumps at `u` and `v`,
the fixed-window epidemic log density equals the one-pass score plus
`log(H0) - H0 * (u - a) - H1 * (b - v)`. With no jumps the fixed-window
score is `-H0 * (b - a)`. The conditional source probabilities agree
for identical paths and parameters. The [course tests](../test/legacy_courses.jl)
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
attendance model. See the [worked history guide](histories.md) for the
scoring laws and full-path moves.

## Changes to states, dates and plotting

| Previous expression or assumption | In 0.6 | Reason |
| --- | --- | --- |
| `DiseaseState(0x01)` or another bit code | `State_S` or `:S`, or a symbol declared in your graph | State names belong to a disease model. No global numeric code is needed. |
| `UInt8(state)` or a bit-mask test | Use `state` as a dictionary key, or `state in graph.infectious` | A model can have any finite number of named states. |
| `convert(Char, state)` | `string(state)` or `graph.labels[state]` | Labels may contain multiple characters. Julia displays an individual symbol with a leading colon. |
| One timestamp for each person and destination in `Events{S}` | Keep `Events{S}` for a one-pass course. For recurrence, use `History(g, initial, window, occurrences)`. | Parallel causes and returns need distinct transition and occurrence identities. |
| Selecting a fixed SEIR color by code | Use the graph's `colors` and `labels` dictionaries, or plot attributes | Default colors follow the declared order. A step changes the count at its recorded time. |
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

The notebooks and both helpers were checked against the merged base before
changing the public API. No cell or shared helper required a call change.

| Notebook | Calls and behavior retained |
| --- | --- |
| [SIR TN-ILM](../examples/SIR%20Simulation/SIR%20TN-ILM%20Simulation%20and%20Inference.ipynb) | `Simulation(pop, states, rf, rp)`, forced delayed observations, `SIRTimeGibbs(link_rate=1.0, reversals=100)`, adaptation freeze, source and order diagnostics. |
| [SIR PhyloILM](../examples/PhyloILM%20SIR%20Simulation/SIR%20Phylo-ILM%20Simulation%20and%20Inference.ipynb) | `Simulation(..., JC69(0.5))`, sequence generation and tree construction, `split_parameters=true`, `risk_update`, risk and substitution traces. |
| [Hagelloch](../examples/1861%20Hagelloch%20Measles/1861%20Hagelloch.ipynb) | Pairwise tuples, the SEIR observation constructor, fixed risk covariance, network-conditioned date batches and posterior network plots. |
| [Tomato spotted wilt virus](../examples/Tomato%20Spotted%20Wilt%20Virus/TSWV.ipynb) | Bounded observation dates, the existing risk constructors, marginalized date proposals within a TN fit, network and parameter summaries. |

All four continue to use `start!` with a supplied RNG, the single-chain
`iterate!` overload, `summary`, retained event and risk fields, and
`TransmissionNetworkPosterior`. The short reruns use 100 sweeps per chain
to check execution. The embedded results are the original full fits.

`SIRTimeGibbs` and reversals require one-pass SIR TN-ILM, finite
nonnegative delay bounds, time-independent finite nonnegative pair rates
and no network prior. In SEIR a proposed parent can still be latent at
a child's exposure. The SIR shortcut is unavailable there. Sequence
inference requires the compact four courses, an explicit source network
and a sequence likelihood on the derived tree. The tree now omits an
unsampled initial lineage with no sampled descendants. Initial samples and
unsampled ancestors of sampled descendants are retained. Pass `nothing`
in the sequence vector for an observed case without a sequence. The
report still contributes epidemic evidence and creates no sampling leaf.
Each sequence needs a sampling date or an initial sample marker. A
PhyloILM fit needs at least one sequence. Use TN-ILM for reports alone.
An epidemic-only source redraw would generally change the genetic target.

The new sampler assumes a fixed roster, fixed initial states and
piecewise-constant intensities. Progression and surveillance may depend on
the epidemic path but cannot depend on the selected transmission link.
There is no sequence model for arbitrary recurrent graphs, unknown roster
size, autonomous external epidemic or general conditional trajectory
sampler in this version.
