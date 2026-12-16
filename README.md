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

Pathogen.jl is a Julia package for individual-level models of infectious diseases (Deardon et al., 2010). It supports stochastic simulation and Bayesian inference for SEIR, SEI, SIR, and SI models. Users can specify how individual risk factors affect susceptibility, transmissibility, latency, removal, and external infection.

![Parameter traces and simulated counts compared with the middle 95% of sampled counts](examples/SIR%20Simulation/posterior.png)

Pathogen.jl infers transmission pathways and unobserved event times.
TN-ILM redraws the transmission network from its conditional distribution.
PhyloILM also accounts for the sequence likelihood when proposing parents.
See the [algorithm overview](https://arxiv.org/abs/2002.05850) and
[multi-chain example](examples/sampler_swaps.jl).

## Installation

To install the current release, press `]` at the Julia prompt and run the following command.

```julia
pkg> add Pathogen
```

To install the development version from the master branch, use the following command instead.

```julia
pkg> add Pathogen#master
```

![Simulated network beside the posterior network](examples/SIR%20Simulation/posterior_tn.png)

## Example notebooks

Open a notebook to see the figures, animations and tables from a full local
run with Pathogen 0.5.0. To try the code, follow the [setup guide](examples/README.md).
Each notebook uses the copy of Pathogen in this repository and defaults to a
short, 100-iteration check when you rerun it.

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

With multiple chains, `start!` seeds independent initialization streams.
The first call to `iterate!` draws one `UInt64` per chain in chain order.
Each chain keeps its own `MersenneTwister` for later calls, independent of
worker scheduling. A single chain uses the supplied RNG directly. Keep and
reuse that RNG when continuing the chain. Exact streams may differ across
Julia and dependency versions and between single-chain and multi-chain runs.

## Sampling and checking histories

Existing `iterate!(rng, mcmc, n, σ)` calls still work. The scalar `σ` sets
the proposal scale for event times. To choose blocks independently, pass an
`EpidemicSampler` in its place. For example, starting from a TN-ILM `mcmc`
with at least two individuals, try four chains and a finite warmup.

```julia
using Pathogen, Random
rng = MersenneTwister(123)
start!(rng, mcmc, 4; attempts=500, progress=false)
sampler = EpidemicSampler(risk_parameters=TransformedMH(),
                          event_times=BatchedEventMoves(1.0; batch_size=5),
                          transmission_network=ConditionalNetworkDraw(true))
iterate!(rng, mcmc, 2500, sampler; adapt_until=500, progress=false)
sampler_statistics(mcmc; burnin=500)
```

Use the same cumulative `adapt_until` when resuming. Positive `adapt_cov`
refreshes the proposal at that interval and once at the cutoff. The default
keeps adapting. Set `adapt_cov=0` for a fixed starting covariance.
The new PhyloILM sampler makes separate risk and substitution decisions.
The scalar entry point retains the joint proposal.

For SIR with fixed nonnegative rates, finite observation windows and no
additional network prior, see `SIRTimeGibbs(link_rate=1.0, reversals=100)`
in the [TN example](examples/sampler_swaps.jl).
This updates each date and shifts groups of strongly linked infections
together. Reversals propose a different infection order and reassign
the affected parents. The threshold is a rate in your model's time units.
Both settings are specific to this example. Use the
default network update for this sampler. See the [conditional derivation
and restrictions](benchmark/mixing/sir_times.md) and [four-chain
comparisons](benchmark/mixing/results.md) before using it.

Initialization now retains a finite observed removal for a person already
infectious at the start. Revision `e88fda4` dropped that event. This can
change the likelihood and fitted histories, even with the same RNG seed.

On modern Julia load the optional diagnostic and plotting packages in your
environment. See the [setup and runnable example](benchmark/mixing/README.md).

```julia
using Plots
import MCMCDiagnosticTools
options = (event_ids=(1, 2), parents=((0, 2), (1, 2)), graph=true,
           custom=(late=d -> count(t -> isfinite(t) && t > 10, d.events.infection),))
table = diagnostics(mcmc; burnin=500, options...)
plot(diagnostic_trace(mcmc; warmup=500, thin=4, options...,
     quantities=("log_posterior", "mean_infection_time", "infection_time_2",
                 "largest_cluster_size", "parent_1_to_2", "late")))
```

Each diagnostic uses every retained sweep in its original chain. Initialization
is row 1, so `burnin=b` starts at row `b + 2`. The legacy `summary` starts at
`b + 1` and supports thinning. In a trace, `warmup` marks the boundary and
`thin` affects only display. Check individual histories and edges even when
the risk parameters look stable. A constant parent, an initial case and a
parameter whose value never enters the likelihood have different meanings.
Use `prior_only` to flag a known unused parameter by name. The core functions
`diagnostic_draws` and `diagnostic_movement` also work without optional packages.

## Inference performance

Inference reuses a likelihood workspace and two transmission-rate cache buffers
within each chain. Removal events subtract the departing infector's contribution
from susceptible hazards, and parameter proposals reuse event ordering when the
event times are unchanged. Dense pairwise risk functions still require quadratic
work and rate storage; these changes do not assume a distance cutoff or discard
small transmission risks.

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
