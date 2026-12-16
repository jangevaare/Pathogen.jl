# Changelog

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
