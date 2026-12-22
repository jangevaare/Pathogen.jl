# Observations and sources

Read [how surveillance works](surveillance.md) before combining visits, reports or windows. Each kind of observation conveys different information. See [genetics](genetics.md) for rules about dated samples.

## From histories to observations

Declare the measurement or reporting law with `observations=law` on an
`EpidemicModel`. Bind observed data with `MCMC(model; data=records)`.
After simulation, `observe(rng, sim)` uses the model's law and returns
`HistoryObservations` for `MCMC(records)`. The returned records carry the
model and law. Supply fitting parameters and priors separately.
`observe(rng, sim, law)` and `MCMC(model, law, data)` still accept an
explicit law.

Use `replay(model, state; data=records)` to score data with the model's
law. Omitting both the law and the data skips surveillance scoring.
Pass an empty collection of `Report` values for observed silence in a
reporting window. Within a visit record, use `false` for a negative
test and `missing` for a missed visit.

To generate replicate measurements from a fitted history and its
parameters, use `observe(rng, fit, draw)`. For a one-pass fit, supply
a probability law explicitly because `EventExtents` gives hard bounds.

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

`source_probabilities` and `sample_sources` require a decomposition of
the acquisition hazards. An assignment identifies the recipient and
source episodes, with `nothing` for an outside source. A parent estimate
is conditional on the recipient episode occurring. For a whole route
or cluster, keep the links from the same history together.

```@docs
Pathogen.EpisodeID
Pathogen.Transmission
Pathogen.source_probabilities
Pathogen.sample_sources
```

## Sequences and trees

For a graph fit, specify the substitution model with `GeneticData`
and supply dated sequence records as `MCMC(model; samples=records, ...)`.
The records are available as `fit.evidence.samples` and
`genealogy(fit, draw)` uses them. Models constructed with samples in
`GeneticData` also work. Supply the sample records once.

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
