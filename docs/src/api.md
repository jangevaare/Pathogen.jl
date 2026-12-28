# Julia reference

Start with [one negative test](start.md) for a complete runnable analysis.
Find a task below or look up a function by name. In Julia, ask about
a name with `?VisitSchedule` at the prompt after `using Pathogen`.

- [Models and histories](process-api.md)
- [Observations and sources](data-api.md)
- [Fitting and updates](fit-api.md)
- [Estimates and diagnostics](results-api.md)

## Find an operation

| Task | Main calls | Explanation |
|:--|:--|:--|
| Describe a disease and simulate | `Population`, `DiseaseProcess`, `Acquisition`, `ILM`, `Simulation`, `simulate!` | [Build a process](histories.md) |
| Inspect one realization | `History`, `Event`, `state_at`, `events_for`, `acquisitions`, `retime`, `saved_outbreak` | [Follow an episode](histories.md) |
| Model observations | `VisitSchedule`, `DelayedReports`, `IndependentObservations`, `CallbackObservation`, `observe` | [Surveillance](surveillance.md) |
| Plan and run an analysis | `recommend`, `infer`, `model_capabilities`, `outbreak_profile` | [Choose an estimator](estimation.md) |
| Constrain or infer hidden histories | `MCMC`, `EventWindow`, `GuidedStart`, `start!`, `iterate!` | [Partly known histories](trajectories.md) |
| Ask an epidemiological question | `EverInfected`, `InfectedBy`, `TransmissionRoute`, `ReproductionNumber` | [Questions about an outbreak](questions.md) |
| Inspect a candidate explanation | `EpidemicState`, `loglikelihood`, `logprior`, `logtarget` | [Models and histories](process-api.md) |
| Compare possible answers | `posterior`, `summary`, `realizations`, `posterior_predictive` | [Read a posterior answer](posterior.md) |
| Read or record numeric draws | `history_draws`, `question_draws`, `question_draws!`, `move_diagnostics` | [Evaluate precision](diagnostics.md) |
| Exchange histories between sequence weights | `TemperedMCMC`, `tune_tempering`, `tempering_diagnostics` | [Genetic tempering](tempering.md) |
| Weight histories as sequences enter the analysis | `annealed_smc`, `ParticleFit`, `particle_estimate` | [Weighted histories](annealing.md) |
| Compare chains on transmissions | `transmission_diagnostics`, `tune_transmission`, `JointIntroductions`, `ChangeSharedSource`, `ClockShift` | [Compare histories](transmission-pilots.md) |
| Build a sampling schedule | `Schedule`, `sampling_plan`, `ConditionalPath`, `EventTimeGibbs`, `PairTimeMove`, `ReverseTransmission`, `UpdateParameters`, `apply_move` | [Available moves](operators.md) |
| Represent rates | `SourceRates`, `FactorizedRates`, `LocalRate`, `RateFormula`, `prepare_rates`, `rate_gradient` | [Computation](computation.md) |
| Recover parents | `source_probabilities`, `sample_sources`, `EpisodeID`, `Transmission` | [Source attribution](../examples/attribution/attribution.ipynb) |
| Use dated samples | `GeneticData`, `SequenceSample`, `genealogy` | [Ancestry and sequences](genetics.md) |
| Summarize transmission | `episode_incidence`, `estimate_Rt`, `cohort_reproduction` | [Reproduction](reproduction.md) |
| Adapt a one-pass fit | `CaseReports`, `DurationConstraint`, `EventOccurrence`, `SIRTimeGibbs` | [Changes in 0.6](migration.md) |

Supply a random generator to `start!` or `infer` for reproducible starts.
Each chain has its own stream. `iterate!(fit, n, plan)` continues those
streams. An explicit generator drives one serial chain, including the
overload that takes a particular chain. Reuse the same advancing
generator when continuing that run. Use the generator received by a
stochastic callback. See [computation](computation.md) for details.

Load each package whose names you use. For example, `using DataFrames`
provides `DataFrame` and `using Distributions` provides `Gamma`.
Use [`simulate!`](@ref)
to advance a simulation and [`iterate!`](@ref) to continue a fit.

## Index by name

```@index
Modules = [Pathogen]
Pages = ["process-api.md","data-api.md","fit-api.md","results-api.md"]
```
