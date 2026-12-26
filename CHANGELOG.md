# Changelog

## 0.6.0 (unreleased)

- Define local disease states and named transitions with `DiseaseGraph`.
  Track repeated episodes, competing causes and returns to susceptibility
  on a fixed roster. The state names `State_S` through `State_R` now refer
  to symbols. The old state bits and numeric conversions have been removed.
- Use `AbstractILM` for dispatch across model families. Use `ILM` for
  marginal inference without sampling networks.
  Reconstruct sources on demand when individual contributions are available.
  Existing one-pass constructors still select TN-ILM or PhyloILM.
- Inspect the same `EpidemicState` in a simulation or a posterior draw.
  Use `replay(fit, draw.state)` for the score components and `logtarget`
  to sum over selected possible sources. Rebuild a one-pass fit with
  `MCMC(fit; tnprior=prior)` to change its assumptions.
- Ask questions such as `EverInfected` and `InfectiousAt`, inspect the
  plan from `recommend` and run it with `infer`. Use `posterior_estimates`
  across chains, cold replicas and weighted particles.
- Simulate and replay complete fixed windows with piecewise-constant rates,
  including empty paths and survival after the last jump. Supply totals,
  lazy pair functions, matrices, structural zeros or factorized rates.
- Generate and score scheduled tests, delayed reports or a custom observation
  law. Estimate observation parameters with explicit priors. The established
  `EventExtents` workflow continues to specify hard bounds.
- Start from visits, reports and pinned dates with `GuidedStart`. Use
  `ConditionalPath` to add, remove or retime episodes. The proposal
  includes the effect on others, including those who stay susceptible.
- Link dated sequence samples to episodes in `PhyloILM`. Reconstruct
  the genealogy after changing a date, infection history or parent.
  Use independent introductions or specify a shared origin.
- Choose event-time updates, linked shifts, transmission reversals and
  subtree moves by their assumptions, including on custom graphs.
  Add these to a one-pass fit with `extra_moves`.
- Update affected rates and rescore changed intervals for local hazards.
  Check any saved draw against full replay. Keep separate score components,
  adaptation and move diagnostics, and use `save_every` to limit storage.
- Use `InferenceQuestion` and `sampling_plan` to select compatible moves and
  estimates. Compare schedules on separate pilot chains with `tune_sampler`,
  including how many random path attempts to make per rate update.
  Use `question_draws!` to record numeric answers without storing every history.
  Integrate over a person's possible paths with `conditional_status` when
  the model and observation process allow it.
- Express simple rates with `RateFormula`, cache declared local features
  and reuse integrated hazards across edits and parameter proposals.
  Use exact Gamma, competing-rate and common-scale updates where supported.
  Dense calculations can group events without changing their times.
  A positive rate or product of pair factors that rounds to zero now
  raises a `DomainError` when evaluated.
- Move paired acquisition dates together or change their order with
  `PairTimeMove`. Reuse unchanged genetic likelihood terms and bound the
  memory used for large sequence alignments.
- Check agreement on introductions and sources with `transmission_diagnostics`.
  Use `tune_transmission` to choose extra moves on separate pilot chains.
  Try two parent changes together with `JointIntroductions` or shift
  acquisition dates and a sequence clock with `ClockShift`.
- Run PhyloILM replicas with different weights on sequence evidence using
  `TemperedMCMC`. Inspect exchanges and round trips, and optionally choose
  the intermediate weights with a separate pilot. When a gap has no
  successful exchanges, `tune_tempering` can use the sequence scores
  to decide where to place the intermediate weights.
- Fit weighted PhyloILM histories with `annealed_smc`. Check how many
  starting histories remain and use `particle_estimate` to trace routes
  through people without samples. `ResampleSources((i,j))` can draw two
  parents together in MCMC or sum over them in a weighted fit. The
  transmission pilot can flag competing shared parents and choose a
  joint draw or test one alternative with `ChangeSharedSource`.
  For a single recipient with many possible sources, use
  `ResampleSources(i; proposals=4)` to compare a few alternatives at a time.
  For two recipients, `ResampleSources((i,j); proposals=4)` can try a
  common source or separate parents in a chain or a weighted fit.
- Count acquisitions and imports with `episode_incidence`. Estimate an
  instantaneous reproduction number with `estimate_Rt` or count the
  transmissions caused by each cohort with `cohort_reproduction`.
- Summarize episode occurrence separately from state at a visit and
  attribution given occurrence. Run the examples in the shared `docs`
  environment. See [example setup](docs/src/examples.md).
- Read the new Documenter manual, with animated examples, comparisons
  with R packages and a guide to choosing and checking sampling methods.
  The notebooks and their companion scripts now live in `docs/examples/`.
- Plot individual histories, links between episodes and traces of named
  parameters. State curves use different line styles and maps use
  different markers in addition to colour.
- Preserve initial exposures and removals, apply simulation stopping
  limits on continuation and check removal-only reports for compatibility
  with the initial states. Handle very small forced-delay probabilities
  and reject forced reports with zero delay mass by removal.
- Keep reported cases without sequences in PhyloILM fits and omit
  unsampled lineages with no sampled descendants from the sequence tree.
  See the [migration guide](docs/src/migration.md) for assumptions and
  compatibility.

## 0.5.0 (unreleased)

- Read all four example notebooks with full-run figures, animations and
  tables already embedded. The notebooks share plot layouts and explain
  how to read the traces, intervals and network comparisons.
- Run the examples against the current checkout in a shared environment
  without a saved chain. Reruns default to the same 100-iteration check
  used in GitHub Actions.
- Use a supplied random number generator for simulation and inference.
- Reduce repeated calculations and memory use during inference by reusing
  buffers and storing sampled networks as sparse matrices.
- Account for event proposal probabilities and recorded transmission sources
  when evaluating a proposed change.
- Include every chain when requesting a pooled summary with `bychain=false`.
  Invalid burn-in and thinning settings now give clearer errors.
- Fix plots that failed on selected iterations, single observations and empty
  degree bins. Correct matrix conversions for events and parameter samples.
- Speed up network plots by drawing links with the same opacity together.
  Each link keeps its endpoints and exact opacity.
- Handle trees with only initial or missing event times without taking the
  minimum of an empty collection.
- Fix copying and indexing of model parameters and priors. Reject vectors
  with the wrong length instead of silently dropping extra values.
- Update dependency calls and test the package on current Julia releases
  while keeping support for Julia 1.1. The notebooks use current stable
  Julia in a separate environment.
