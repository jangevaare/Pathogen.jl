# Estimates and diagnostics

[Check the draws](diagnostics.md) for agreement on the estimates you will report. For reproduction over time, decide [which question you mean](reproduction.md) before you count cases.

## Questions about an outbreak

The named constructors produce `InferenceQuestion` values. Person
indices refer to the roster. Use `InfectedBy(recipient, source)` for
attribution, with source `0` for an outside acquisition. Use
`TransmissionRoute(source, recipient, ...)` for an ordered route.
`InfectionDate`, `Before`, `InfectedBy` and
`TransmissionRoute` condition on the specified acquisitions or episodes
existing. Report the probability that the answer is defined alongside
the estimate. `ReproductionNumber` gives the realized number of
direct children per acquired episode in a cohort, counted through
the chosen cutoff. For a renewal estimate from incidence, see
`estimate_Rt`.

```@docs
Pathogen.source_ranking
Pathogen.transmission_probabilities
Pathogen.target_draws
Pathogen.selected_histories
Pathogen.saved_outbreak
Pathogen.realizations
Pathogen.posterior_predictive
Pathogen.posterior
Pathogen.outbreak_measures
Pathogen.outbreak_distribution
Pathogen.state_probabilities
Pathogen.epidemic_trajectory
Pathogen.RealizationSet
Pathogen.PosteriorResult
Pathogen.OutbreakRealization
Pathogen.CustomQuestion
Pathogen.InferenceQuestion
Pathogen.EverInfected
Pathogen.InfectiousAt
Pathogen.EpisodeCount
Pathogen.InfectionDate
Pathogen.Before
Pathogen.InfectedBy
Pathogen.IntroductionCount
Pathogen.TransmissionRoute
Pathogen.ReproductionNumber
Pathogen.ParameterValue
Pathogen.ClockRate
```

## Saved histories and estimates

Use `question_draws(result)` and `posterior_estimates(result)` with
the result's plan, or pass another question or collection of questions.
For a fit without a saved plan, supply the questions explicitly.
Tempering summaries use the cold chains. Particle summaries retain
normalized weights and initial ancestry. The estimate averages over
the states where the question has an answer. Its `occurrence` is the
fraction of chain draws or the particle mass with a defined answer.

```@docs
Pathogen.HistoryDraw
Pathogen.summary
Pathogen.history_draws
Pathogen.conditional_status
Pathogen.question_draws
Pathogen.question_draws!
Pathogen.posterior_estimates
Pathogen.move_diagnostics
Pathogen.transmission_diagnostics
```

## Transmission over time

```@docs
Pathogen.episode_incidence
Pathogen.estimate_Rt
Pathogen.cohort_reproduction
```
