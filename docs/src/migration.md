# Moving an analysis to Pathogen 0.6

If you fit SI, SIR, SEI or SEIR from case reports in 0.5, the familiar
`Simulation`, `observe`, `MCMC`, `start!` and `iterate!` calls still
work. Keep the same records, bounds, entry states and model family
to retain the original conditioning. Use a fixed-window model when
you need to infer hidden cases or score survival through a known
end of follow-up.

Rebuild serialized simulations, fits, chains and plans from the
original data and settings. Their stored types changed in 0.6, including
since the development version at the head of PR #69
(`46edcd7fa4dd01b6012b7861e53680f81e4c8ede`). Export old draws as dates,
assignments and parameter values from the version that wrote them.
A supported state imported in 0.6 starts a fresh chain with new tuning
and a new random stream.

```@contents
Pages = ["migration.md"]
Depth = 2
```

## Keep the model family you intend

| Model | Source treatment |
| --- | --- |
| `ILM` | Integrates over sources. A model that supplies only total acquisition hazards can simulate and fit without any pair rates. |
| `TNILM` | Retains one source per acquisition. Non-sequence one-pass calls that omit the model tag still select this family. |
| `PhyloILM` | Retains links and uses sequences to score dated ancestry. |

`TransmissionNetworkILM` and `PhylodynamicILM` remain aliases for
`TNILM` and `PhyloILM`. If a method in 0.5 used `M <: ILM` or
`M <: Pathogen.IndividualLevelModel` for dispatch on all families,
use `M <: AbstractILM`. The name `ILM` now selects the marginal model.
The old `NoTransmission()` marker becomes `nothing` for an event with
no transmission. An acquisition from outside the roster has a
`Transmission` whose source is `nothing`. `EndogenousTransmission` and
`ExogenousTransmission` remain available for person-level networks.

To switch a one-pass analysis to marginal inference, change the model
when you construct the simulation or observation records. The
[Hagelloch example](../examples/hagelloch/hagelloch_ilm.jl) uses the
same roster, covariates and date bounds with this choice.

| Task | Retained sources | Marginal ILM |
| --- | --- | --- |
| Simulate | `Simulation(pop, states, rf, rp)` | `Simulation(ILM, pop, states, rf, rp)` |
| Supply case dates | `EventObservations{SEIR}(onset, removed)` | `EventObservations{SEIR}(ILM, onset, removed)` |
| Construct the fit | `MCMC(obs, ee, pop, rf, priors)` | `MCMC(obs, ee, pop, rf, priors)` |
| Update dates and risks | `iterate!(rng, fit, n, Σ, 1.0; condition_on_network=true, event_batches=10)` | `iterate!(rng, fit, n, Σ, 1.0; event_batches=10)` |
| Average over posterior sources | `TransmissionNetworkPosterior(fit; burnin=b+1)` | `source_probabilities(fit; burnin=b+1)` |
| Retrieve one source assignment | `chain.transmission_network[k]` | `sample_sources(rng, fit, chain, k)` |

In a TNILM, `condition_on_network=false` changes how dates are proposed.
The fit still scores and saves a network. In an ILM, the saved posterior
integrates over parents. Use `SourceRates` on a graph to enable source
reconstruction, or to fit a TNILM or PhyloILM. A network prior requires
retained links. An ordinary marginal ILM can still read pair covariates
when evaluating hazards.

When averaging source probabilities, report the probability that
the acquisition occurred and the parent probability given that
acquisition. For a cluster or route, use links from the same history.
With sequence data, a conditional parent estimate uses the rest of
that history's links. For an exact sum during scoring, see
`logtarget(fit, state; integrate_sources=:all)` or supply selected
child episode IDs. The method holds dates and parameters fixed and
limits the number of assignments it enumerates. Averaging parent
probabilities after fitting leaves the original weights on histories
in place.

## Specify the model and bind the records

The family-first graph constructors from PR #69 remain available.
The two constructor calls below produce the same model.

```julia
model = EpidemicModel(ILM, graph, pop, initial, window, rates; observations=law)
model = ILM(pop, graph, rates; initial, window, observations=law)
```

You can also use `EpidemicModel(pop, graph, rates; initial, window,
transmission=:marginal, observations=law)`. The keyword defaults to
`:retain`, which selects TNILM, or PhyloILM when you also supply
`genetics`. A graph can be a `DiseaseGraph` or use a preset such as
`SIR` or `:SIS`. Give one entry state per person.

| PR #69 call or convention | Consolidated call | Reason |
| --- | --- | --- |
| `observe(rng, sim, law)` | Set `observations=law` when building the model, then call `observe(rng, sim)`. | The measurement law travels with the model. The explicit law argument still works. |
| `MCMC(model, law, data; parameters, priors)` | With a model that declares the law, call `MCMC(model; data=data, parameters, priors)`. | A model can be fitted to different records under the same law. The positional form still works. |
| `HistoryObservations(model, law, data)` | With a model that declares the law, call `HistoryObservations(model, data)`. | Read the law as `records.law` or `records.model.observations`. Both constructors work. |
| `GeneticData(substitution, samples)` on a PhyloILM | Construct it with `GeneticData(substitution)` and pass `samples=samples` to `MCMC`. | Dated sequence records can vary independently of the model. Supply them once, either way. |
| `genealogy(model, history, links)` with samples in the model | `genealogy(fit, draw)` uses the fitted samples. You can still supply `samples` to the model form. | A reusable model can carry the substitution law while the fit carries the samples. |
| `fit.event_observations = new_obs` on a one-pass fit | `newfit = MCMC(fit; event_observations=new_obs)` | Starts a separate fit for the replacement records. The old scores still refer to their original data. |

Inspect the scientific configuration with `fit.model` and the
bound data, dated sequences and event windows with `fit.evidence`.
Treat model inputs and records as read-only once used in a fit.
`observe(rng, sim)` returns records with the model and measurement
law. `MCMC(records; parameters, priors)` takes fitting values separately
from the simulation state.
`observe(rng, fit, draw)` generates a replicate under the fitted
observation law, holding that draw's path and parameters fixed.
Supply a measurement law explicitly for a one-pass fit.

## Inspect or import a state

`EpidemicState(history; transmissions, parameters)` holds one
possible path, its retained links and a parameter setting. Use
`nothing` for the entire link collection in an ILM. Access the state
as `sim.state` or `draw.state`. Existing accessors including
`sim.history`, `sim.sources`, `draw.history`, `draw.sources`,
`draw.parameters` and `draw.score` still work. One-pass chains keep
their date, network and parameter column accessors. Treat states
taken from a fit as read-only.

| PR #69 call or convention | Consolidated call | Reason |
| --- | --- | --- |
| `getfield(draw, :history)` or other direct field access | `draw.history`, `draw.sources`, `draw.parameters` or `draw.state` | A draw stores one state and its scores. |
| `MarkovChain{SIR,TNILM}(events, net, rp, logp)` | `MarkovChain(rng, fit, EpidemicState(events, net, (risk=rp,)))` | The receiving fit checks the starting state and recalculates its score. Use `start!(rng, fit, state)` to append a checked chain. |
| `replay(fit, draw)` | The same call, or `replay(fit, state)` | Read the five log contributions using the fit's model, evidence and priors. |

For a one-pass genetic state include `substitution=sm` in the parameter
tuple with its `risk` value. Imported compact events use the course's
event IDs. For a fixed-window state, the fitted model supplies fixed
parameters and the state supplies values for the parameters with
priors. `sum(replay(fit, draw))` gives the sum of the epidemic,
observation, source, genetic and prior terms. To check the current
state when thinning, use `replay(fit, chain.current)`. The last saved
draw may be from an earlier sweep.

## Use a schedule and keep the questions

Existing tuple calls such as
`iterate!(fit, n; moves=(ResamplePath(), UpdateParameters()))` and
`sampling_plan(fit, (ResamplePath(), UpdateParameters()), q)` still
work on graph fits. A `Schedule` gives the same ordered moves a form
that can be reused with a chain, tempering or sequential Monte Carlo
when the moves support those targets.

| PR #69 call or convention | Consolidated call | Reason |
| --- | --- | --- |
| `sampling_plan(fit, (ResamplePath(), UpdateParameters()), q)` | `sampling_plan(fit, Schedule(ResamplePath(), UpdateParameters()), q)` | Reuse the schedule with different questions for the same fit. |
| `iterate!(fit, n, Σ, 0.5; event_batches=10, adapt_until=b)` for one-pass TNILM | `s = Schedule(0.5; risk_covariance=Σ, event_batches=10)` then `iterate!(fit, n, s; adapt_until=b)` | Keep the same date batches and proposal adaptation through sweep `b`. The positional call still works. |
| `InferenceQuestion(:source, i, j)` | `InfectedBy(i, j)` | Ask whether person `j` infected person `i`, given that the specified episode of `i` occurred. The symbolic form still works. |
| Build a plan, start chains and run warmup and production separately | `plan = recommend(fit, q)` and `result = infer(rng, fit, plan; warmup=250, sweeps=1000)` | Inspect the model assessment and chosen schedule, then run the plan with fresh tuning. |
| `posterior_estimates(fit, plan)` | `posterior_estimates(result)` for a result that keeps the plan | Reuse the saved questions for chain draws, cold tempering draws or weighted particles. You can also pass questions directly. |

Check the adaptation cutoff when switching calls. The positional
one-pass call with a date width adapts throughout the run by default.
With a schedule or plan, `iterate!` defaults to `adapt_until=0`.
Set `adapt_until` to the last warmup sweep, counted from initialization.
An ordinary `infer` run does this for you unless a pilot has already
fixed the proposals.

Use `Schedule` with `path_attempts` to control how many random-person
path updates are attempted per sweep. Include path updates when episode
counts are unknown. With `recommend`, inspect the schedule, any pilot
comparisons and the reasons in the displayed plan. A short pilot can
miss plausible histories. Check precision and agreement on your
questions across independent production runs.

`infer` returns ordinary chains by default. Use `algorithm=:tempering`
or `algorithm=:smc` with sequence data where appropriate. A particle
result gives a weighted estimate. Its `occurrence` column is the
particle mass where the question is defined. For MCMC the same column
is the fraction of retained draws. See the [question constructors](results-api.md)
and [fitting reference](fit-api.md).

## Continue a fit reproducibly

Continue a chain with the fit that started it. This applies even when
the current history has the same score under a new fit. Two analyses
can agree at one set of dates and have different date bounds or
priors elsewhere. To reuse a starting point after changing the fit,
call `start!(rng, newfit, chain.current.state)`. This checks the state
against the new evidence without importing old draws or adaptation.
For one-pass states every risk parameter must have a prior. Use
`nothing` for an absent group in both parameters and priors, or an
empty vector for both if a callback expects a vector.

Each chain has a private stream from initialization. Use
`start!(rng, fit, chains)` to seed independent starts and
`iterate!(fit, n, plan)` or the existing date-width form to continue
on those streams. One serial chain can still use an explicit generator
in `iterate!`. In that case reuse the same advancing generator for
later calls. A call across several chains or a distributed call uses
the chains' own streams. Supply the same schedule and settings for
continuation and load any named callbacks on the workers.

In 0.5, a no-generator call on a single one-pass chain used Julia's
default generator. In 0.6, it continues the chain's private stream.
For one-pass fits, `start!(fit, 4)` now adds all four chains or throws
`Pathogen.StartExhausted`. Check the date bounds, feasible sources
and hazards if initialization fails.

Row one is initialization. With every sweep saved, `burnin=b+1` discards
that row and `b` saved warmup sweeps. `infer` stores initialization
and selected production draws, so its default `burnin=1` drops
initialization. With thinning or changes in the recording interval,
check `chain.saved_sweeps`. `save_every=0` advances `chain.current`
without a new saved draw. Keep complete draws for new questions or
retrospective attribution.

## Choose follow-up separately from surveillance

The one-pass likelihood scores the first jump's identity with
`log(rate / total)` and continues through the last event. It omits the
wait to the first event and survival after the last. An empty history
has zero epidemic log score. This convention applies at any one-pass
simulation `tmax`. To fit the same convention with a graph, use
`conditioning=:legacy` and supply an initial history. Only the dates of its given transitions can change.

Fixed-window replay includes survival before the first and after the
last event, including histories with no events. Use this convention
with hidden infection status or recurrence. For the same
time-homogeneous hazards, let `H0` be the total hazard at entry, `H1`
the total just after the last jump and `[a, b]` the process window.
If the first and last jumps occur at `u` and `v`, the fixed-window
epidemic log density equals the one-pass score plus
`log(H0) - H0 * (u - a) - H1 * (b - v)`. With no jumps the
fixed-window score is `-H0 * (b - a)`.

`EventExtents` describes hard date bounds in a one-pass workflow. Its
score omits the observation delay density and the probability of
silence. To use negative tests, missed visits or reporting gaps as
evidence, declare a law such as `VisitSchedule`, `DelayedReports` or
`CallbackObservation`. `replay(model, state)` omits surveillance
scoring when no data and no law are passed. Supply
`replay(model, state; data=records)` to use the declared law. An empty
report collection denotes observed silence.

In a one-pass simulation, `observe(rng, sim, onset_delay, removal_delay;
force=true)` truncates onset delays at removal, including the bound
for discrete delays. An impossible forced report now raises an error.
Without forcing, an onset after removal can suppress both records.
Recorded delays can extend past the simulation stop. On a graph,
`DelayedReports(...; force=true)` normalizes the delay law before
the specified suppression transition and still applies detection and
coverage. See [surveillance](surveillance.md).

## Update one-pass code

| Earlier call or convention | Version 0.6 | Reason |
| --- | --- | --- |
| `DiseaseState(0x01)`, `UInt8(state)` or a bit-mask test | Use `State_S` or `:S`, and test named states with `state in graph.infectious`. | States are symbols. The four named constants and iteration over courses remain supported. |
| `convert(Char, state)` | `string(state)` or `graph.labels[state]` | State labels can have multiple characters. |
| One date per person and destination in `Events{S}` | Keep `Events{S}` for a one-pass course. Use `History(graph, initial, window, events)` for recurrence. | Graph events identify the transition and the occurrence. |
| `MCMC(obs, ee, pop, rf, priors)` with an entry marker in `obs` | `MCMC(obs, ee, pop, states, rf, priors)` with known entry states | The default roster starts susceptible. Entry markers must agree with the supplied states. |
| `simulate!(sim; tmax=t)` with `t` before the current time | Construct a new `Simulation` to start again. | A continuation advances a process prospectively. |
| `generate(Tree, events, obs.infection, net)` to show the sampled leaves | `generate(Tree, events, obs, net)` | The observation form uses only the people with sequences for sampled leaves. The date-vector method still treats every dated person as sampled. |
| Gaussian proposals or independent continuous priors for all four stationary frequencies in a one-pass built-in substitution model | Supply point masses at four frequencies that sum to one and give a covariance over substitution rates only. | This keeps frequencies on the simplex. For uncertain frequencies, use a graph substitution callback with three free coordinates. |

With compact dates, `-Inf` marks a stage reached at entry and `NaN`
marks a stage never entered in the recorded course. Entry stages form
a prefix. For a removal-only record such as
`EventObservations{SIR}([NaN], [5.0])`, give `[State_I]` if the person
was infectious at entry. For someone susceptible or exposed at entry,
a finite removal now requires an onset report. Use fixed-window
inference to allow an unobserved onset before a recorded removal.

A zero latency bound in `EventExtents{SEI}` or `EventExtents{SEIR}`
ties exposure and onset. Batch proposals move the common date once
per sweep when it can move, so seeded draws may differ from older
versions. `History(events, window)` converts compact dates using
transition-column order, then roster order, for tied jumps.
Fixed-window likelihoods require distinct jump dates. For rounded
observations, use intervals that allow the underlying order to vary.
Converting storage leaves the likelihood convention to the model.

Keep using `SIRTimeGibbs` with an eligible SIR TNILM, or use
`extra_moves` for dates and links where the bounds and dates allow
them. Use date batches for ties. In a one-pass PhyloILM,
`DA_couple=true` proposes acquisition dates with parents in the same
batch. With `event_batches=0` those batches are skipped. Use
`DA_couple=false` for separate parent proposals or include a source
move in `extra_moves`. The split parameter and custom `risk_update`
options are still available. See [choosing updates](choosing.md).

One-pass sequence workflows can use `nothing` in the sequence vector
for a reported case without a sequence. The report still contributes
epidemic evidence. A PhyloILM needs at least one sequence. Use TNILM
for retained sources with reports alone. For recurrent infections use
[dated samples](genetics.md) with stable sample IDs and collection
times. The compatible episode is checked after path edits. Independent
introductions have independent roots by default on a graph. A one-pass
tree keeps the shared origin at the first finite event.

## Run the examples

Notebooks and accompanying scripts live under `docs/examples/` and
share `docs/Project.toml`. Use `julia --project=docs test/examples.jl`
in place of `julia --project=examples examples/check.jl`. To find the
shared environment from a notebook in `docs/examples/<name>/`, set
`docs_dir = joinpath(@__DIR__, "..", "..")`. See
[running the examples](examples.md) for setup and short reruns.
