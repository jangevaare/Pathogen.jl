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
| Describe a disease and simulate | `Population`, `DiseaseGraph`, `Transition`, `EpidemicModel`, `Simulation`, `simulate!` | [Build a process](histories.md) |
| Inspect one realization | `History`, `Event`, `state_at`, `events_for`, `acquisitions`, `retime`, `replay` | [Follow an episode](histories.md) |
| Model observations | `VisitSchedule`, `DelayedReports`, `IndependentObservations`, `CallbackObservation`, `observe` | [Surveillance](surveillance.md) |
| Constrain or infer hidden histories | `MCMC`, `EventWindow`, `GuidedStart`, `start!`, `iterate!` | [Partly known histories](trajectories.md) |
| Specify estimates | `InferenceQuestion`, `sampling_plan`, `tune_sampler`, `posterior_estimates` | [Choose an estimator](estimation.md) |
| Read or record numeric draws | `history_draws`, `question_draws`, `question_draws!`, `move_diagnostics` | [Evaluate precision](diagnostics.md) |
| Exchange histories between sequence weights | `TemperedMCMC`, `tune_tempering`, `tempering_diagnostics` | [Genetic tempering](tempering.md) |
| Weight histories as sequences enter the analysis | `annealed_smc`, `ParticleFit`, `particle_estimate` | [Weighted histories](annealing.md) |
| Compare chains on transmissions | `transmission_diagnostics`, `tune_transmission`, `JointIntroductions`, `ChangeSharedSource`, `ClockShift` | [Compare histories](transmission-pilots.md) |
| Build a sampling schedule | `ConditionalPath`, `EventTimeGibbs`, `PairTimeMove`, `ReverseTransmission`, `UpdateParameters`, `apply_move` | [Available moves](operators.md) |
| Represent rates | `SourceRates`, `FactorizedRates`, `LocalRate`, `RateFormula`, `prepare_rates`, `rate_gradient` | [Computation](computation.md) |
| Recover parents | `source_probabilities`, `sample_sources`, `EpisodeID`, `Transmission` | [Source attribution](../examples/attribution/attribution.ipynb) |
| Use dated samples | `GeneticData`, `SequenceSample`, `genealogy` | [Ancestry and sequences](genetics.md) |
| Summarize transmission | `episode_incidence`, `estimate_Rt`, `cohort_reproduction` | [Reproduction](reproduction.md) |
| Adapt a one-pass fit | `EventObservations`, `EventExtents`, `RiskFunctions`, `RiskParameters`, `RiskPriors`, `SIRTimeGibbs` | [Changes in 0.6](migration.md) |

The exclamation mark in `start!` and `iterate!` indicates that they
change the supplied fit. For graph fits, supply a random generator
to `start!` to seed the chains. With several chains, `iterate!` continues
each chain's own stream. The [reproducibility guide](computation.md)
explains one-pass and single-chain calls. In a callback, use the
generator you receive.

Pathogen also re-exports names from DataFrames, Distributions and
PhyloModels. For example, `Gamma` is a distribution from Distributions.
The name `next!` comes from ProgressMeter. Use [`simulate!`](@ref)
to advance a simulation and [`iterate!`](@ref) to continue a fit.

## Index by name

```@index
Modules = [Pathogen]
Pages = ["process-api.md","data-api.md","fit-api.md","results-api.md"]
```
