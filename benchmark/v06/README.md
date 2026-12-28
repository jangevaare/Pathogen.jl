# How much work does one source estimate require?

The [measurements](results.md) compare two answers to the same question
on exactly the same saved outbreaks. The **draw** estimator counts how
often the recorded transmission link goes to the named source. The
**conditional** estimator averages over compatible sources for the same
dates, parameters and other links. A slower calculation per draw can
still provide a more precise answer in a fixed amount of time.

These short synthetic studies check the implementation. A public health
analysis needs a longer run and a review of its assumptions, movement,
agreement across chains and precision for each question of interest.

## Three comparisons

| Study | Records held fixed | Question |
|---|---|---|
| Recurrent SIS | A had two negative tests and missed a third visit. B acquired infection at a known time and remained infectious. | Did A infect B? The independent calculation in [the interaction test](../../test/interaction_oracle.jl) gives 0.135538478. |
| One-pass SIR | 24 of 40 residents reported an infection and a removal. Each infection date lies in the two days up to its report. Each removal date lies in the day up to its report. | Did resident 4 infect resident 12? Dates and parents can both change. |
| Two sequences | An infectious entrant and a later case each have one sampled base. They differ. Dates, rates and the clock are fixed. | Did the entrant infect the later case? Integrating over the two possible origins gives 0.440383707. |

In the sequence example, write `m = 1 - exp(-0.5)`. The internal
origin contributes twice the epidemic rate of the external origin.
The different observed bases multiply its relative likelihood by
`m`. Normalizing gives `2m / (1 + 2m)`. The script checks this value
independently. Its Monte Carlo error after integrating over origins is
zero. There is no meaningful ratio of error to runtime for that constant.

## Run from a checkout

Use the package environment on Julia 1.10.14 with one Julia thread, one
BLAS thread and optimization level zero. Retain the manifest when comparing
revisions. The [studies](examples.jl) specify every input.

```sh
export OPENBLAS_NUM_THREADS=1
export JULIA_LOAD_PATH="@:@stdlib"
julia --project=. --startup-file=no -t1 -O0 -e 'using Pkg; Pkg.instantiate(); using Pathogen'
julia --project=. --startup-file=no -t1 -O0 benchmark/v06/measure.jl
julia --project=. --startup-file=no -t1 -O0 benchmark/likelihood.jl
```

The first command installs and precompiles dependencies. In a fresh
process [the measurement script](measure.jl) times loading the package
with those caches already present. It then records the first construction,
first pilot and first production setup for each study. The reported
compilation time comes from Julia's cumulative compiler clock during
those calls. Later studies can reuse compiled methods from earlier ones.

## Read the tables

- **Planning.** Each study fixes the move schedule and compares estimators.
  Planning uses `MersenneTwister(52)`. The start search must find two
  supported states, one per chain, before considering additional states.
  The repeated pilot takes two refinement sweeps, eight warmup sweeps and
  32 measured sweeps per chain. Four batches per chain estimate error.
  A final check requests B's absent second episode. A correct comparison
  reports insufficient evidence for a ranking.
- **Sampling.** Production uses `MersenneTwister(53)`. Each chain runs 32
  warmup sweeps and one preparation sweep. From this point three timed
  repetitions begin with identical chain states and random streams. Each
  repetition saves 256 sweeps per chain. The table reports median elapsed
  time and allocations. Only the first repetition contributes to the
  scientific estimates. Replaying the same random stream creates no
  additional evidence.
- **Storage.** Julia's `Base.summarysize` estimates the in-memory size of
  each chain and, separately, the measured draws with their sweep numbers.
  These two sizes overlap. Allocations during a sweep also include temporary
  work that the garbage collector can reclaim.
- **Reading answers.** After a first untimed call, each estimator reads
  the same 512 retained states three times. The reported cost per answer
  is the median elapsed time divided by 512. Precision per second is
  `1 / (MCSE² × seconds)`, including sampling and reading the answer.
  Higher values mean less estimated error at a given computational cost.
  A dash means the quantity is unavailable. Split R-hat near one alone
  cannot establish convergence.
- **Likelihood.** [The separate calculation](../likelihood.jl) replays the
  same SIR history with every hazard recomputed or with updates restricted
  to affected rates. For each method it either reuses the workspace or
  constructs a fresh one. Five timed calls follow a warmup call. Each must
  agree with the public complete-data log likelihood.

Timing is sensitive to other work on the machine. Compare revisions with
the same evidence, environment, schedule and accuracy goal on an otherwise
idle host. Timing thresholds are deliberately absent from the test suite.

For the SI and SEIR studies, the [date comparison](date_scans.md) holds
parameters fixed and uses the same number of attempted dates across
three schedules. It reports elapsed time and coverage for both roster sizes.

## Repeat a teaching study

Use Julia 1.13 from the repository root. Run one lesson per process.
Choose `sis`, `attribution`, `progression`, `sir`, `phylo`, `hagelloch` or
`tomato`. The short version exercises the same planning and reporting code.

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
PATHOGEN_FULL_RUN=true PATHOGEN_DECISIONS="$PWD/decisions" julia --project=docs benchmark/v06/studies.jl sis
```

The full study workflow keeps the log, manifest and one file per primary
MCMC decision. Match the analysis ID in the log to the file name. The
plan contains the starting states, moves, estimator choices, adaptation
policy and measured work. The saved random stream starts immediately
before production. The lesson source records the original seeds.
For the field studies, compare the number of distinct dates visited
for the same person or plant across chains and inspect correlations
with the rate scale. See [equal work across date schedules](date_scans.md)
for a separate experiment that fixes the rates.

To reproduce a decision, load the same lesson's helper definitions in
the same module and software environment. Only load files you trust.
This example replays the SIS analysis without timing the candidates again.

```julia
using Pathogen, Serialization
module Lesson
include("docs/examples/sis/first_study.jl")
end
saved = deserialize(only(readdir("decisions"; join=true)))
fit = infer(saved.production, saved.plan.problem, saved.plan;
            warmup=saved.warmup, sweeps=saved.sweeps, save_every=saved.save_every)
posterior_estimates(fit)
```
