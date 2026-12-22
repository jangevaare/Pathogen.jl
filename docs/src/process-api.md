# Models and histories

Start from a [disease course](decisions.md). Use names for possible transitions and numeric IDs for particular events. An episode starts with an acquisition or is present at entry.

## Study population and model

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
