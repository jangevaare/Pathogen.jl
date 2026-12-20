# Pathogen.jl
[![DOI](https://zenodo.org/badge/35234698.svg)](https://zenodo.org/badge/latestdoi/35234698)
[![Latest Release](https://img.shields.io/github/release/jangevaare/Pathogen.jl.svg)](https://github.com/jangevaare/Pathogen.jl/releases/latest)
[![License](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE.md)

[![test-lts](https://github.com/jangevaare/Pathogen.jl/actions/workflows/test-lts.yml/badge.svg)](https://github.com/jangevaare/Pathogen.jl/actions/workflows/test-lts.yml)
[![test-stable](https://github.com/jangevaare/Pathogen.jl/actions/workflows/test-stable.yml/badge.svg)](https://github.com/jangevaare/Pathogen.jl/actions/workflows/test-stable.yml)
[![test-nightly](https://github.com/jangevaare/Pathogen.jl/actions/workflows/test-nightly.yml/badge.svg)](https://github.com/jangevaare/Pathogen.jl/actions/workflows/test-nightly.yml)
[![codecov.io](http://codecov.io/github/jangevaare/Pathogen.jl/coverage.svg?branch=master)](http://codecov.io/github/jangevaare/Pathogen.jl?branch=master)

Authors: Justin Angevaare, Zeny Feng, Rob Deardon

![Simulated SIR counts and network snapshots at five times](examples/SIR%20Simulation/epiplot.png)

Pathogen.jl is a Julia package for stochastic simulation and Bayesian
inference with individual-level models of infectious diseases. Use SI,
SIR, SEI, SEIR, SIS, SIRS or SEIRS, or define a finite disease graph with your
own state names, competing transitions and recurrent episodes.

![Simulated SIR counts and the middle 95% of sampled counts across four chains](examples/SIR%20Simulation/posterior.png)

Choose `ILM` for histories and risks with sources integrated
out. If the hazard separates by source, recover source probabilities
after fitting. Choose `TNILM` to retain who infected whom in each draw.
Choose `PhyloILM` to use [dated genetic samples](docs/genetics.md),
including samples from recurrent infections. The [migration guide](docs/migration.md)
explains how to retain the statistical assumptions of an existing analysis.

## Installation

To use the unreleased 0.6 interfaces from this checkout, run
`julia --project=. -e 'using Pkg; Pkg.instantiate()'` at the repository
root. Start Julia there with `julia --project=.`. The package supports
Julia 1.1 and later 1.x releases. The notebooks use Julia 1.13 or later.

To install the current release, press `]` at the Julia prompt and run the following command.

```julia
pkg> add Pathogen
```

To install the development version from the master branch, use the following command instead.

```julia
pkg> add Pathogen#master
```

![Simulated network beside the posterior network](examples/SIR%20Simulation/posterior_tn.png)

## Infer whether an episode occurred

A negative test at the end of follow-up can mean that someone recovered,
never acquired infection, or is still infectious. Here a known person's
entire SIS history is uncertain. The fit uses total rates directly.

```julia
using Pathogen, Random
T = log(4.0)
pop = Population(DataFrame(id=[1]))
model = EpidemicModel(ILM, DiseaseGraph(:SIS), pop, [:S],
                      (0, T), (acquire=0.5, recover=0.5))
tests = VisitSchedule([(1, T)]; sensitivity=0.8, specificity=0.9)
fit = MCMC(model, tests, [false])
start!(MersenneTwister(601), fit, 4)
iterate!(fit, 5000; moves=(ConditionalPath(),))
display(summary(fit; burnin=501))
```

The exact probability of any acquisition is 5/17. The probability of
being infectious at the visit is 2/17. For this model, you can also
average over all possible paths for this person. These two estimates
are exact because both rates are fixed and nobody else is at risk.

```julia
questions = (InferenceQuestion(:ever, 1), InferenceQuestion(:infectious, 1))
plan = sampling_plan(fit, questions...)
display(plan)
display(posterior_estimates(fit, plan; burnin=501, thin=100))
```

For a new analysis, pass the plan to `iterate!` or compare compatible
plans with `tune_sampler`. See [estimating transmission](docs/estimation.md)
for a worked example, faster hazard calculations and two ways to
summarize reproduction through an outbreak.

Run
`julia --project=. "examples/SIS Simulation and Inference/sis_visits.jl"` for the derivation, a simulated
interacting population, intermittent visits and an ascertainment check.
The [history guide](docs/histories.md) shows how to define hazards,
generate and score observations, fix known paths and reconstruct parents.
For strong constraints, [start from observations](docs/trajectories.md).
[Choosing moves](docs/operators.md) covers uncertain dates, unknown
cases, transmission links and parameter updates.
The [examples guide](docs/examples.md) also covers severity-dependent
reporting, a nine-state model and the conventional Hagelloch fit.

## Example notebooks

Start with [SIS simulation and inference](examples/SIS%20Simulation%20and%20Inference/SIS%20Simulation%20and%20Inference.ipynb).
Compare the chance of a past episode with the chance of being infectious
today. See the [setup guide](docs/examples.md) for the shared environment
and how to run a short check in a fresh kernel.

| Example | What to look for |
| --- | --- |
| [Source attribution](examples/Source%20Attribution/Source%20Attribution.ipynb) | Recover a transmission route after fitting without networks. |
| [Disease progression and reporting](examples/Disease%20Progression%20and%20Reporting/Disease%20Progression%20and%20Reporting.ipynb) | Follow a branching disease course and see how coverage affects detection. |
| [SIR transmission network](examples/SIR%20Simulation/SIR%20TN-ILM%20Simulation%20and%20Inference.ipynb) | Compare chains on dates, order and infection sources. |
| [SIR phylogeny](examples/PhyloILM%20SIR%20Simulation/SIR%20Phylo-ILM%20Simulation%20and%20Inference.ipynb) | Fit a sequence model and trace dated samples across episodes. |
| [1861 Hagelloch measles](examples/1861%20Hagelloch%20Measles/1861%20Hagelloch.ipynb) | Use precomputed covariates in a conventional ILM and a TNILM. |
| [Tomato spotted wilt virus](examples/Tomato%20Spotted%20Wilt%20Virus/TSWV.ipynb) | Relate bounded dates to evidence from scheduled inspections. |

![Simulated SIR network with a moving time marker on the corresponding curves](examples/SIR%20Simulation/epianimation.gif)

## Citation and more information
This package is detailed in [Pathogen.jl: Infectious Disease Transmission Network Modeling with Julia](https://doi.org/10.18637/jss.v104.i04), in the Journal of Statistical Software.

    @article{pathogenjl,
      title   = {Pathogen.jl: Infectious Disease Transmission Network Modeling with Julia},
      author  = {Angevaare, Justin and
                 Feng, Zeny and
                 Deardon, Rob},
      year    = {2022},
      journal = {Journal of Statistical Software},
      volume  = {104},
      number  = {4},
      pages   = {1–30},
      url     = {https://www.jstatsoft.org/index.php/jss/article/view/v104i04},
      doi     = {10.18637/jss.v104.i04}}

## Random number generators

Random simulation and inference methods accept an optional first positional
`rng::AbstractRNG`. Calls without it use Julia's default RNG. These calls assume
you have already constructed the corresponding `sim` and `mcmc` objects.

```julia
using Pathogen, Random
rng = MersenneTwister(123)
simulate!(rng, sim; tmax=100.0)
obs = observe(rng, sim, Uniform(); seq_len=100) # SI/SEI example
start!(rng, mcmc; attempts=100)
iterate!(rng, mcmc, 100, 1.0)
```

The supplied RNG controls event simulation, observation delays, pathogen
sequences, chain initialization, proposals, and acceptance decisions. The same
RNG-first convention applies to stochastic `generate` methods and the internal
`initialize` and `update!` methods.

For one-pass fits with multiple chains, `start!` seeds independent initialization streams.
The first call to `iterate!` draws one `UInt64` per chain in chain order.
Each chain keeps its own `MersenneTwister` for later calls, independent of
worker scheduling. A single chain uses the supplied RNG directly. Keep and
reuse that RNG when continuing the chain. Exact streams may differ across
Julia and dependency versions and between single-chain and multi-chain runs.
For cross-version checks, compare fixed inputs and reference probabilities.
Use StableRNGs for repeatable test streams and allow for differences in the
sampling algorithms used by dependencies.

For a fixed-window history fit, `start!(rng, fit, 4)` seeds four independent
streams. `iterate!(fit, n)` continues each chain's stream. Use
`distributed=true` with workers that have loaded Pathogen and the model
callbacks. A single serial history chain can also take an explicit RNG.

## Scoring and storage

Use `replay(fit, draw)` to recompute the log density from scratch. It
contains epidemic, conditional source, observation, prior and genetic
terms. Proposal corrections affect acceptance only. A retained network
contributes the conditional probabilities of its links, normalized over
eligible sources including outside pressure. If supplied, `TNPrior` weights
enter that normalization. Initial states are conditioned upon.

A move that redraws parents can cancel the corresponding assignment
probabilities in its acceptance ratio. It still needs to score any
fixed links whose probabilities have changed. A coupled genetic move
also checks reverse date bounds under the proposed parents and scores
the resulting genealogy. See the [move guide](docs/operators.md).

Use `replay(fit, draw; incremental=true)` to compare against updates
of the [affected hazards](docs/histories.md#choose-how-to-compute-rates).
The one-pass TN and genetic fits reuse event order and pairwise buffers.
Their rate storage is quadratic in population size. Conventional fits
can evaluate pairs on demand. Recorded one-pass networks use sparse
Boolean matrices. Posterior means can be dense.

Use a separate `LikelihoodWorkspace` per concurrent evaluation. Rates and
transmissions returned by the internal `loglikelihood` with a workspace
are borrowed until its next use. A partial log density need not bound
the answer, so the old `early_decision_value` argument has no effect.

Run `julia --project=. benchmark/likelihood.jl 200 400 800` to measure
warmed likelihood time and allocations, excluding compilation and setup.
