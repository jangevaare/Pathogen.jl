# Observations and sources

Read [how surveillance works](surveillance.md) before combining visits, reports or windows. Each kind of observation conveys different information. See [genetics](genetics.md) for rules about dated samples.

## From histories to observations

```@docs
Pathogen.HistoryObservations
Pathogen.observe
Pathogen.VisitSchedule
Pathogen.DelayedReports
Pathogen.Report
Pathogen.IndependentObservations
Pathogen.CallbackObservation
Pathogen.observation_loglikelihood
Pathogen.EventWindow
```

## Sources of infection

```@docs
Pathogen.EpisodeID
Pathogen.Transmission
Pathogen.source_probabilities
Pathogen.sample_sources
```

## Sequences and trees

```@docs
Pathogen.SequenceSample
Pathogen.GeneticData
Pathogen.genealogy
Pathogen.generate
```

## One-pass courses and bounds

```@docs
Pathogen.Events
Pathogen.EventObservations
Pathogen.EventExtents
Pathogen.RiskFunctions
Pathogen.RiskParameters
Pathogen.RiskPriors
```

## Network views and prior weights

```@docs
Pathogen.AbstractTransmissionNetwork
Pathogen.TransmissionNetwork
Pathogen.TransmissionNetworkDistribution
Pathogen.TNDistribution
Pathogen.TransmissionNetworkPrior
Pathogen.TNPrior
Pathogen.TransmissionNetworkPosterior
Pathogen.TNPosterior
Pathogen.EndogenousTransmission
Pathogen.ExogenousTransmission
Pathogen.innerjoin
Pathogen.leftantijoin
Pathogen.mean
Pathogen.mode
```
