# Measured work in the three examples

These measurements come from a local build of the 0.6 refactor.
The [protocol](README.md) describes the
data, seeds, timing, memory accounting and precision calculations. Other
jobs shared the machine, so these wall times describe this run only.

The pilot preferred the recorded link for recurrent infections. On the
longer production sample the conditional estimate had a smaller Monte
Carlo error, 0.0247 compared with 0.0371. Its split R-hat of 1.0108
also warrants a longer run. The pilot is a starting point for choosing
how to compute an answer.

For the 40 residents the conditional estimate had much lower error on
the same histories. In the sequence study the dates and rates determine
the conditional probability exactly. Its Monte Carlo error is zero even
though either source is possible. The effective draw count for the
sampled link can exceed 512 because it is estimated from batch means
and can reflect negative correlation between successive draws.

Julia 1.10.14 on Linux, x86_64, icelake-client. Julia threads 1. BLAS threads 1. Optimization level 0.
Loading Pathogen in a fresh process took 2.673 s.

## Recurrent infections in two people

First construction took 1.342 s, first planning 12.467 s and first production setup 0.139 s. Julia recorded 13.877 s of compilation during these calls.

The repeated pilot took 0.0177 s. Start search and setup took 0.0025 s. Attempts per chain to find the first valid state were 1 and 1.
The planner considered 1 alternative and used 0.
The planner reported `ranked` after 32 rounds. It retained `conditional` with the `draw` estimator.

Setup and warmup took 0.00216 s, followed by 0.00047 s preparing the measured sweeps.

| Pilot estimator | Estimate | Monte Carlo error | Seconds | Trace |
|---|---:|---:|---:|---|
| conditional | 0.1770833 | 0.077852 | 0.009726 | varying |
| draw | 0.140625 | 0.076318 | 0.009323 | varying |

The median time for 512 chain sweeps was 0.0738 s. One chain sweep took 144.2 μs and allocated 51702 bytes. Each chain occupied 338115 bytes on average, including 314114 bytes for its retained draws.

| Estimator | Probability | Monte Carlo error | Split R-hat | Effective draws | μs per answer | Precision per second |
|---|---:|---:|---:|---:|---:|---:|
| draw | 0.1308594 | 0.0371094 | 1.00933 | 82.7517 | 3.033 | 9635.31 |
| conditional | 0.1210937 | 0.0247396 | 1.0108 | 108.153 | 6.789 | 21140.1 |

## One infection at most in each of 40 residents

First construction took 0.501 s, first planning 5.762 s and first production setup 0.212 s. Julia recorded 6.055 s of compilation during these calls.

The repeated pilot took 0.1821 s. Start search and setup took 0.0038 s. Attempts per chain to find the first valid state were 1 and 1.
The planner reported `ranked` after 32 rounds. It retained `sir` with the `conditional` estimator.

Setup and warmup took 0.02534 s, followed by 0.00277 s preparing the measured sweeps.

| Pilot estimator | Estimate | Monte Carlo error | Seconds | Trace |
|---|---:|---:|---:|---|
| conditional | 0.0833483 | 0.0014116 | 0.139439 | varying |
| draw | 0.046875 | 0.046875 | 0.138633 | flat |

The median time for 512 chain sweeps was 1.0175 s. One chain sweep took 1987.3 μs and allocated 609197 bytes. Each chain occupied 1595073 bytes on average, including 1552459 bytes for its retained draws.

| Estimator | Probability | Monte Carlo error | Split R-hat | Effective draws | μs per answer | Precision per second |
|---|---:|---:|---:|---:|---:|---:|
| draw | 0.0878906 | 0.0332031 | 1.00717 | 72.8586 | 4.852 | 889.319 |
| conditional | 0.0823530 | 0.000433242 | 1.00108 | 263.937 | 9.972 | 5.21002e+06 |

## A source question with two sequences

First construction took 0.202 s, first planning 13.265 s and first production setup 0.114 s. Julia recorded 13.516 s of compilation during these calls.

The repeated pilot took 0.1694 s. Start search and setup took 0.0022 s. Attempts per chain to find the first valid state were 1 and 1.
The planner considered 1 alternative and used 0.
The planner reported `ranked` after 32 rounds. It retained `fixed` with the `conditional` estimator.

Setup and warmup took 0.00120 s, followed by 0.00053 s preparing the measured sweeps.

| Pilot estimator | Estimate | Monte Carlo error | Seconds | Trace |
|---|---:|---:|---:|---|
| conditional | 0.4403837 | 0.0 | 0.158955 | fixed |
| draw | 0.421875 | 0.022873 | 0.142479 | varying |

The median time for 512 chain sweeps was 0.0592 s. One chain sweep took 115.6 μs and allocated 164022 bytes. Each chain occupied 318611 bytes on average, including 294778 bytes for its retained draws.

| Estimator | Probability | Monte Carlo error | Split R-hat | Effective draws | μs per answer | Precision per second |
|---|---:|---:|---:|---:|---:|---:|
| draw | 0.4492188 | 0.0211323 | 0.999167 | 555.128 | 2.927 | 36890.1 |
| conditional | 0.4403837 | 0 | — | — | 96.676 | — |

## A pilot with no answer

B had no second episode in any of the 32 comparison rounds. The pilot was inconclusive and retained the original `conditional` schedule. It did not infer zero probability for any source.

## Allocation changes worth checking

An earlier development build of this refactor used the same evidence,
seeds and sweep counts on this host. The comparison spans changes to
observation support, source proposals and initialization during development. Both runs gave the same production estimates
and retained data sizes. The later code allocated more temporary
memory per sweep. This change has not been isolated to a particular
function. A comparison of allocation profiles at the intended
optimization level would help locate it. The fluctuating host load
makes wall-time differences harder to interpret.

| Study | Earlier bytes per sweep | Later bytes per sweep | Change |
|---|---:|---:|---:|
| Recurrent infections | 47,067 | 51,702 | +9.8% |
| 40 residents | 584,808 | 609,197 | +4.2% |
| Two sequences | 163,811 | 164,022 | +0.1% |

## Full and incremental likelihoods

All 12 configurations agreed with the public log likelihood. Reusing a
workspace for the incremental calculation required 272 temporary bytes
at all three population sizes in this run.

| People | Hazard calculation | Workspace | Milliseconds | Allocated bytes | Log likelihood |
|---:|---|---|---:|---:|---:|
| 40 | full | fresh | 0.1016 | 8592 | -60.730143175 |
| 40 | full | reused | 0.0986 | 5904 | -60.730143175 |
| 40 | incremental | fresh | 0.0730 | 4240 | -60.730143175 |
| 40 | incremental | reused | 0.0694 | 272 | -60.730143175 |
| 80 | full | fresh | 0.3915 | 19184 | -140.143233480 |
| 80 | full | reused | 0.3836 | 11664 | -140.143233480 |
| 80 | incremental | fresh | 0.2688 | 6672 | -140.143233480 |
| 80 | incremental | reused | 0.2648 | 272 | -140.143233480 |
| 160 | full | fresh | 1.6395 | 31328 | -320.449652915 |
| 160 | full | reused | 1.6954 | 23184 | -320.449652915 |
| 160 | incremental | fresh | 1.1013 | 11088 | -320.449652915 |
| 160 | incremental | reused | 1.1232 | 272 | -320.449652915 |
