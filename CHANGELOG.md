# Changelog

## 0.5.0 (unreleased)

- Run all four example notebooks against the current checkout. They now use
  the same environment, work without previously saved results, and offer
  short runs for checking the code.
- Use a supplied random number generator for simulation and inference.
- Reduce repeated calculations and memory use during inference by reusing
  buffers and storing sampled networks as sparse matrices.
- Account for event proposal probabilities and recorded transmission sources
  when evaluating a proposed change.
- Include every chain when requesting a pooled summary with `bychain=false`.
  Invalid burn-in and thinning settings now give clearer errors.
- Fix plots that failed on selected iterations, single observations and empty
  degree bins. Correct matrix conversions for events and parameter samples.
- Handle trees with only initial or missing event times without taking the
  minimum of an empty collection.
- Update dependency calls and test the package on current Julia releases
  while keeping support for Julia 1.1.
