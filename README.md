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
SIR, SEI, SEIR, SIS or SIRS, or define a finite disease graph with your
own state names, competing transitions and recurrent episodes.

![Simulated SIR counts and the middle 95% of sampled counts across four chains](examples/SIR%20Simulation/posterior.png)

Choose `ContinuousTimeILM` for histories and risks with sources integrated
out. A TN-ILM also retains who infected whom. For a decomposable conventional
fit, you can recover source probabilities afterwards. A PhyloILM checks
proposed links against sequence data on the derived tree. It supports the
four one-pass courses. See the [algorithm overview](https://arxiv.org/abs/2002.05850)
and the [0.6 migration guide](docs/migration.md).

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
model = EpidemicModel(ContinuousTimeILM, DiseaseGraph(:SIS), pop, [:S],
                      (0, T), (acquire=0.5, recover=0.5))
tests = VisitSchedule([(1, T)]; sensitivity=0.8, specificity=0.9)
fit = MCMC(model, tests, [false])
start!(MersenneTwister(601), fit, 4)
iterate!(fit, 5000)
display(summary(fit; burnin=501))
```

The exact probability of any acquisition is 5/17. The probability of
being infectious at the visit is 2/17. Run
`julia --project=. "examples/SIS Simulation and Inference/sis_visits.jl"` for the derivation, a simulated
interacting population, intermittent visits and an ascertainment check.
The [history guide](docs/histories.md) shows how to define hazards,
generate and score observations, fix known paths and reconstruct parents.
The [examples guide](docs/examples.md) also covers severity-dependent
reporting, a nine-state model and the conventional Hagelloch fit.

## Example notebooks

Each notebook shows a full four-chain fit and checks how well the chains
agree on infection histories. The [setup guide](docs/examples.md) explains
how to choose sampler settings and compare fits. Rerunning uses this checkout
and defaults to a short check of 100 sweeps per chain.

1. [SIR simulation with a transmission network](examples/SIR%20Simulation/SIR%20TN-ILM%20Simulation%20and%20Inference.ipynb)
2. [SIR simulation with a phylogenetic model](examples/PhyloILM%20SIR%20Simulation/SIR%20Phylo-ILM%20Simulation%20and%20Inference.ipynb)
3. [The 1861 Hagelloch measles outbreak](examples/1861%20Hagelloch%20Measles/1861%20Hagelloch.ipynb)
4. [Tomato spotted wilt virus](examples/Tomato%20Spotted%20Wilt%20Virus/TSWV.ipynb)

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
`initialize`, `update!`, and `_accept` methods.

For one-pass fits with multiple chains, `start!` seeds independent initialization streams.
The first call to `iterate!` draws one `UInt64` per chain in chain order.
Each chain keeps its own `MersenneTwister` for later calls, independent of
worker scheduling. A single chain uses the supplied RNG directly. Keep and
reuse that RNG when continuing the chain. Exact streams may differ across
Julia and dependency versions and between single-chain and multi-chain runs.

For a fixed-window history fit, `start!(rng, fit, 4)` seeds four independent
streams. `iterate!(fit, n)` continues each chain's stream. Use
`distributed=true` with workers that have loaded Pathogen and the model
callbacks. A single serial history chain can also take an explicit RNG.

## Inference performance

The one-pass TN and phylogenetic samplers reuse a likelihood workspace and two transmission-rate cache buffers
within each chain. Removal events subtract the departing infector's contribution
from susceptible hazards, and parameter proposals reuse event ordering when the
event times are unchanged. Dense pairwise risk functions still require quadratic
work and rate storage. Conventional fits evaluate pair contributions on
demand. Fixed-window fits can avoid pair evaluation altogether with total
rates, or use sparse candidates and factorized rates for exact structural
models. The [history guide](docs/histories.md#choose-how-to-calculate-risks)
explains the assumptions behind each representation.

Sampled `TransmissionNetwork.internal` matrices now use Julia's sparse Boolean
matrix storage. Matrix indexing and construction from dense Boolean matrices
remain supported. Posterior network distributions remain dense because different
samples can assign many possible parents to each individual.

The internal `loglikelihood` function accepts a `workspace` keyword. Outputs that
use its rate and transmission buffers are borrowed until the next evaluation
with that workspace; calls without a workspace return independent buffers.
Use a separate workspace for each concurrent evaluation. The legacy
`early_decision_value` keyword is accepted but does not prune partial likelihoods:
continuous-time log-density contributions can be positive.

Run `benchmark/likelihood.jl` in an environment containing this checkout to measure
warmed likelihood time and allocations at increasing population sizes. These
measurements exclude compilation and fixture construction.

`RiskFunctions`, `RiskParameters`, and `Population` retain the concrete types of
supplied functions, parameter vectors, and storage so Julia can specialize risk
calculations. Custom risk functions can still introduce type uncertainty. For
covariate calculations, capture a typed column once rather than indexing the
heterogeneous DataFrame inside every pairwise call:

```julia
susceptibility = let values = pop.risks[!, :riskfactor1]
    (params, pop, i) -> params[1] * values[i]
end
```

Event-time acceptance includes the reverse-to-forward proposal density ratio.
Each batch evaluates both densities in the same event order, recomputing bounds
as times change. A batch with no reverse support is rejected. For coupled
phylogenetic updates, the reverse bounds use the proposed transmission network.
Stored `log_posterior` values include the epidemic likelihood, parameter priors,
sequence likelihood when present, and the conditional probabilities of recorded
transmission sources. Source probabilities use the available transmission rates,
multiplied by `TNDistribution` weights when supplied, and normalized for each
recipient. Initial disease states are conditioned upon and add no source factor.

Fixed-network proposals include changes in these source probabilities. When a
proposal redraws parents, the source factors cancel against the proposal density
only for the recipients redrawn. Default TNILM updates still integrate out the
network during parameter and event moves, then sample the full network from its
conditional distribution. Proposal corrections affect acceptance decisions and
are not included in stored posterior values.
