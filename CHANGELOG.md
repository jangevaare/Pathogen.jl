# Changelog

## 0.6.0 (unreleased)

### Describe the study

- Define transitions by their starting and ending states. Use a cause when two routes connect the same states. The SI, SEI, SIR, SEIR, SIS, SIRS and SEIRS presets use the same process as a custom model.
- Use a single chronology for simulation and inference. Each acquisition identifies an episode, including a return to infection after recovery.
- Bind visits, delayed reports, known paths, dated specimens and case reports to one study. An unknown event can still occur. A known absence excludes it.
- Allow a separate pair of onset or removal delay bounds for each person in `CaseReports`.
- Choose a fixed observation window or condition on the first event in a known case series.
- Change a transition rate without losing its role as an acquisition. Bind exact dates, forbidden events and complete paths before supplying a starting history.

### Fit the model

- Supply parameters and priors by name. Evaluate a state with `logtarget` and inspect its contributions with `components=true`. Use `loglikelihood` for a complete history without its prior.
- Request a static recommendation, or let the planner prepare starts and compare schedules with a fixed amount of work or a shared time budget. Only production draws enter the answer.
- Run independent chains with `threaded=true` and thread-safe callbacks. Each chain keeps its own stream and workspace while sharing the study data. To compare schedules concurrently in a fixed-work pilot, pass `pilot=(threaded=true,)` to `recommend`. A shared time limit keeps the pilot serial.
- Use `LocalRate(f, values; parameters)` to reuse weights for repeated pair covariates. One-pass rate preparation can integrate exposure over shared intervals at risk.
- Random path moves visit distinct hidden people in shuffled order. With more attempts than people, each new pass starts another shuffle. The pilot reports expected coverage from every random path move. This changes seeded draws for a move with multiple attempts and more than one hidden person.
- Accumulate proposal covariances within each chain. The package no longer needs OnlineStats or OnlineStatsBase.
- An assessment of one schedule is separate from a ranking of several. Use `CustomQuestion(...; always_defined=true)` for a quantity defined in every history. Pathogen checks that claim during the pilot and fit.
- For eligible complete case reports, the pilot compares two `CaseTimeSweep` updates. Both visit every free date in shuffled order. One averages over possible sources and the other keeps a sampled network fixed during the pass. The pilot includes the conditional SIR sweep when eligible.
- Use `RateAllocation` for compatible additive rates. When monitoring an input such as the distance exponent, the automatic pilot can compare two and six rate passes for each date strategy. It can adjust a scalar proposal width during warmup. Match pilot results by `schedule_id` and inspect `rate_passes`. A ranked plan keeps that width fixed. Inspect proposal counts with `move_diagnostics(fit; include_walks=true)`.

### Read the answer

- Keep the requested episode, estimator and selected histories when ranking sources or making a transmission matrix. Distinguish susceptibility after recovery from susceptibility before a first infection.
- Preserve rare outcomes in the posterior distribution of introduction and offspring counts, even when the other source has probability indistinguishable from one. Conditional counts share one traversal when requested together.
- Use `posterior` for an individual question. Report how often an episode occurred alongside the estimate given that episode. Check simulation error separately.
- Inspect cold draws or weighted particles using the same questions. Keep related events, origins and specimen ancestry together with `realizations`.
- Request `epidemic_trajectory(fit; distribution=true)` for the probability of each infectious count at each time or each new episode count per interval.
- Use `posterior_predictive` to repeat measurements or simulate a fresh outbreak. Compare the simulated records with observed records on the same scale.

### Explore the fitted studies

- Use the original seven inspection dates and first symptom map for the TSWV pepper example.
- Each of the [worked notebooks](docs/src/examples.md) contains its own data, Julia code and Makie figures. The manual shows results from full runs without repeating the fits during the build.
- Use [nine days of staff reports](docs/examples/onsets/onsets.ipynb) to check whether a fitted model reproduces a large peak and a quiet final day in the same series.
- Load a Makie backend to plot posterior answers, inspect state probabilities and check production chains. Circular markers use fill, outlines and labels alongside the colourblind-friendly palette.
- See the full distribution of counts over time with `epidemicplot(fit)` and the joint distribution of two parameters with `posteriorplot(x, y)`.
- Compare possible sources by acquisition interval with `posteriorplot(sources; acquisition, cutpoints)`. The [Hagelloch](docs/examples/hagelloch/hagelloch.ipynb) and [greenhouse](docs/examples/tomato/tomato.ipynb) studies show both the probabilities within each interval and the averages across dates.

### Moving from an earlier release

Julia 1.10 or later is required for the numerical package. The illustrated
manual uses Julia 1.13. Rebuild existing fits from the original records.
The old event columns, positional risk adapters and saved chain formats
have been retired. See the [migration guide](docs/src/migration.md).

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
