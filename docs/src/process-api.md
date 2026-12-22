# Models and histories

Start from a [disease course](decisions.md). Use names for possible transitions and numeric IDs for particular events. An episode starts with an acquisition or is present at entry.

## Study population and model

`ILM(pop, disease, rates; initial, window)` integrates over sources.
`TNILM` retains a source assignment per acquisition and `PhyloILM` adds
a model for dated sequences. The family-first `EpidemicModel` constructors
also accept a preset course or graph. `EpidemicModel(pop, disease, rates;
initial, window)` defaults to retained sources. Use `transmission=:marginal`
for an ILM. Supply `SourceRates` to use retained sources or to reconstruct
sources from a marginal fit.

An `EpidemicState` holds one history, its transmissions when retained, and
its parameters. A simulation exposes `sim.state` and a saved draw exposes
`draw.state`. Model inputs and evidence belong to the fit, and each
chain owns its restart state and tuning. Treat saved draws and shared
model inputs as read-only.

```@docs
Pathogen.Population
Pathogen.AbstractILM
Pathogen.ILM
Pathogen.TNILM
Pathogen.PhyloILM
Pathogen.TransmissionNetworkILM
Pathogen.PhylodynamicILM
Pathogen.EpidemicModel
Pathogen.EpidemicState
```

## States and transitions

```@docs
Pathogen.DiseaseGraph
Pathogen.Transition
Pathogen.transition
Pathogen.DiseaseStateSequence
Pathogen.SI
Pathogen.SIR
Pathogen.SEI
Pathogen.SEIR
Pathogen.DiseaseState
Pathogen.DiseaseStates
Pathogen.State_S
Pathogen.State_E
Pathogen.State_I
Pathogen.State_R
```

## Rates and score calculations

`replay(fit, draw)` recomputes the epidemic, source, observation, prior and
genetic contributions. Use `sum(score)` for the full log target or
`logtarget` for a powered genetic target or an exact sum over selected
source assignments. The full replay is available independently of the
sampler's cached calculations.

Fixed follow-up scores survival from entry through the end of the process
window, including histories with no jumps. `conditioning=:legacy`
conditions on a first jump and ends the score at the last jump. Use
fixed follow-up to infer whether an episode occurred. See
[the conditioning conventions](migration.md#Choose-follow-up-separately-from-surveillance).

```@docs
Pathogen.SourceRates
Pathogen.FactorizedRates
Pathogen.LocalRate
Pathogen.RateFormula
Pathogen.prepare_rates
Pathogen.rate_gradient
Pathogen.HistoryScore
Pathogen.LikelihoodWorkspace
Pathogen.replay
```

## Simulations and recorded changes

```@docs
Pathogen.Simulation
Pathogen.simulate!
Pathogen.Event
Pathogen.History
Pathogen.events_for
Pathogen.acquisitions
Pathogen.state_at
Pathogen.state_counts
Pathogen.retime
```
