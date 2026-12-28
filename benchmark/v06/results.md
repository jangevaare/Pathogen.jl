# Measured work in the three examples

This first run used core revision `21b752d` before the additional search for distinct starts. Other jobs shared the host. Wall times describe this run only. See the [measurement protocol](README.md) for the fixed work and the differences between the two estimators.

Julia 1.10.14 on Linux, x86_64, icelake-client. Julia threads 1. BLAS threads 1. Optimization level 0.
Loading Pathogen in a fresh process took 9.426 s.

## Recurrent infections in two people

First construction took 1.181 s, first planning 12.287 s and first production setup 0.119 s. Julia recorded 13.507 s of compilation during these calls.

The repeated pilot took 0.0146 s. Start search and setup took 0.0013 s. Each chain found a valid start on its first attempt.
The planner reported `ranked` after 32 rounds. It retained `conditional` with the `draw` estimator.

| Pilot estimator | Estimate | Monte Carlo error | Seconds | Trace |
|---|---:|---:|---:|---|
| conditional | 0.17708333333333331 | 0.07785170452100196 | 0.009516 | varying |
| draw | 0.140625 | 0.07631839730928017 | 0.00931 | varying |

The median time for 512 chain sweeps was 0.0324 s. One chain sweep took 63.2 μs and allocated 47067 bytes. Each chain occupied 338115 bytes on average, including 314114 bytes for its retained draws.

| Estimator | Probability | Monte Carlo error | Split R-hat | Effective draws | μs per answer | Precision per second |
|---|---:|---:|---:|---:|---:|---:|
| draw | 0.1308594 | 0.0371094 | 1.00933 | 82.7517 | 1.756 | 21832.7 |
| conditional | 0.1210937 | 0.0247396 | 1.0108 | 108.153 | 3.702 | 47694.7 |

## One infection at most in each of 40 residents

First construction took 0.419 s, first planning 4.605 s and first production setup 0.194 s. Julia recorded 4.936 s of compilation during these calls.

The repeated pilot took 0.1532 s. Start search and setup took 0.0036 s. Each chain found a valid start on its first attempt.
The planner reported `ranked` after 32 rounds. It retained `sir` with the `conditional` estimator.

| Pilot estimator | Estimate | Monte Carlo error | Seconds | Trace |
|---|---:|---:|---:|---|
| conditional | 0.08334834253403159 | 0.0014116492259072847 | 0.107739 | varying |
| draw | 0.046875 | 0.046875 | 0.106941 | flat |

The median time for 512 chain sweeps was 0.9585 s. One chain sweep took 1872.1 μs and allocated 584808 bytes. Each chain occupied 1595073 bytes on average, including 1552459 bytes for its retained draws.

| Estimator | Probability | Monte Carlo error | Split R-hat | Effective draws | μs per answer | Precision per second |
|---|---:|---:|---:|---:|---:|---:|
| draw | 0.0878906 | 0.0332031 | 1.00717 | 72.8586 | 6.455 | 943.079 |
| conditional | 0.0823530 | 0.000433242 | 1.00108 | 263.937 | 15.190 | 5.51353e+06 |

## A source question with two sequences

First construction took 0.321 s, first planning 11.400 s and first production setup 0.210 s. Julia recorded 11.892 s of compilation during these calls.

The repeated pilot took 0.0386 s. Start search and setup took 0.0016 s. Each chain found a valid start on its first attempt.
The planner reported `ranked` after 32 rounds. It retained `fixed` with the `conditional` estimator.

| Pilot estimator | Estimate | Monte Carlo error | Seconds | Trace |
|---|---:|---:|---:|---|
| conditional | 0.44038370713517144 | 0.0 | 0.032494 | fixed |
| draw | 0.421875 | 0.022872657959731247 | 0.027443 | varying |

The median time for 512 chain sweeps was 0.0499 s. One chain sweep took 97.5 μs and allocated 163811 bytes. Each chain occupied 318611 bytes on average, including 294778 bytes for its retained draws.

| Estimator | Probability | Monte Carlo error | Split R-hat | Effective draws | μs per answer | Precision per second |
|---|---:|---:|---:|---:|---:|---:|
| draw | 0.4492188 | 0.0211323 | 0.999167 | 555.128 | 4.029 | 43078.1 |
| conditional | 0.4403837 | 0 | — | — | 117.719 | — |

## A pilot with no answer

B had no second episode in any of the 32 comparison rounds. The pilot was inconclusive and retained the original `conditional` schedule. It did not infer zero probability for any source.
