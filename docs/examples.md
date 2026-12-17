# Run Pathogen.jl examples

## Try the 0.6 scripts

Start from the repository root with
`julia --project=. -e 'using Pkg; Pkg.instantiate()'`. The first three
scripts use the package environment. They need neither Jupyter nor saved
chains.

```sh
julia --project=. "examples/SIS Simulation and Inference/sis_visits.jl"
julia --project=. "examples/Source Attribution/attribution.jl"
julia --project=. "examples/Disease Progression and Reporting/severity_reports.jl"
```

- [SIS visits](../examples/SIS%20Simulation%20and%20Inference/sis_visits.jl) starts with an exact negative-test calculation.
  It then simulates two interacting people, schedules tests and withholds
  one person's whole history. Compare `p_acquired` with `p_infectious`,
  inspect conditional dates and sources and change the assumed sensitivity.
- [Attribution](../examples/Source%20Attribution/attribution.jl) sums joint probabilities over the possible
  sources for two unordered infection dates. A conventional fit reconstructs
  sources after sampling. A TN fit retains them.
- [Severity reports](../examples/Disease%20Progression%20and%20Reporting/severity_reports.jl) models detection, a reporting
  delay, late entry, gaps and suppression at recovery. Two short fits show
  how to fix ascertainment or give it an informative prior.

The remaining scripts use Julia 1.13 or later with plotting, data and
sampler dependencies in the examples environment.

```sh
julia --project=docs -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
julia --project=docs "examples/Disease Progression and Reporting/custom_course.jl"
julia --project=docs "examples/1861 Hagelloch Measles/hagelloch_ilm.jl"
julia --project=docs -e 'include("examples/PhyloILM SIR Simulation/slice_risk.jl"); display(summary(slice_example(); burnin=101))'
```

When comparing Julia versions, keep the input data fixed. To generate
the SIS visits with a separate stable stream, run this command after
instantiating the examples environment.

```sh
julia --project=docs -e 'using StableRNGs; include("examples/SIS Simulation and Inference/sis_visits.jl"); sis_visits(; data_rng=StableRNG(618))'
```

The `data_rng` argument controls simulation and observation. The fit uses
its own streams. Even with a stable generator, a change to a sampling
algorithm can change the data. Save the realized visits, known paths and
initial states for an exact comparison. The [validation script](../benchmark/validation.jl)
fixes them explicitly and checks posterior estimates against analytic
targets with Monte Carlo error.

The [nine-state example](../examples/Disease%20Progression%20and%20Reporting/custom_course.jl) plots a simulated trajectory.
To save it from a headless session use
`GKSwstype=100 julia --project=docs -e 'include("examples/Disease Progression and Reporting/custom_course.jl"); savefig(custom_course(), "course.png")'`.
The [Hagelloch example](../examples/1861%20Hagelloch%20Measles/hagelloch_ilm.jl) keeps the notebook's individual
data, risks, observations and delay bounds and fits a conventional ILM.
The [slice example](../examples/PhyloILM%20SIR%20Simulation/slice_risk.jl) runs a one-pass source-aware SIR fit.
The [migration guide](migration.md) shows the corresponding calls
side by side. For a short automated check of all six scripts run
`GKSwstype=100 julia --project=docs test/examples.jl`.

Use the [longer comparisons](../benchmark/validation.md) for Monte Carlo
uncertainty, timing and checks of case order. The short automated check
only verifies that the workflows execute.

## Read the notebooks

Each [notebook](../README.md#example-notebooks) contains a full fit with
four independently initialized chains. Start with a question about the
epidemic and see which sampler choices affect the answer.

| Example | Question | Sampler choice |
| --- | --- | --- |
| SIR transmission network | Which of two people was infected first? | Draw individual dates, shift linked infections and try reversing a transmission. |
| SIR phylogeny | Do the chains agree on both dates and sequence evolution? | Split the risk and substitution steps, try slice sampling and use smaller batches of dates. |
| Hagelloch measles | Did infection come from inside or outside the study? | Use different fixed proposal widths for seven risks and interpret the rate at observed distances. |
| Tomato spotted wilt virus | What happened between inspections? | Tune the risk and date steps separately and sum over possible sources. |

## Run a notebook

Use Julia 1.13 or later and Jupyter with a Julia kernel. From the repository
root, run both commands.

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
jupyter lab examples
```

The notebooks activate [the shared Julia environment](Project.toml) under
`docs/`. Its `[sources]` entry loads the checkout one level above. To refresh
an older manifest, run `Pkg.resolve()` before `Pkg.instantiate()`. Each
example has its own folder with the data and scripts it uses. They share
[plotting functions](figures.jl). The phylogeny example also includes
[slice_risk.jl](../examples/PhyloILM%20SIR%20Simulation/slice_risk.jl). The latter uses LogDensityProblems.jl to
describe the current risk conditional and AbstractMCMC.jl to step a
SliceSampling.jl sampler. The example environment keeps these dependencies
out of the core package.

Open a notebook in its own directory, select the Julia kernel and run all
cells in order. By default each chain uses 500 initialization attempts
and 100 sweeps, enough to check the code and plots. Rerunning replaces
the displayed results in your session and writes figures to `output/`.
Save a copy if you want to keep both versions. Use the embedded plots to
read the saved fits. Some standalone illustrations show earlier runs.

For a full run, set `full_run = true` in the first code cell or start
Jupyter with `PATHOGEN_FULL_RUN=true`. Run one notebook at a time.
The saved fits used Julia 1.13.5. Random streams and timings can vary
with package versions and hardware. All counts below are **per chain**.

| Example | Initialization attempts | Sweeps | Warmup | Retained draws |
| --- | ---: | ---: | ---: | ---: |
| SIR transmission network | 5,000 | 10,000 | 2,000 | 8,000 |
| SIR phylogeny | 5,000 | 5,000 | 1,000 | 4,000 |
| Hagelloch measles | 25,000 | 50,000 | 25,000 | 25,000 |
| Tomato spotted wilt virus | 12,500 | 12,500 | 2,500 | 10,000 |

## What to change in a sweep

A sweep combines updates that preserve the same posterior. A Gibbs step
draws from the distribution of one block given the others. A Metropolis
step proposes a change and can reject it. A date near the edge of its
reporting window has less room to move on one side. Pathogen accounts
for the different forward and reverse proposal densities when deciding
whether to accept a batch of dates.

Choose which quantities move together. A joint risk proposal can follow
strong correlations, but a single unlikely change can reject the whole
block. Smaller batches do more likelihood work. A proposal width is a
tuning choice. Changing the observation window or prior changes the model.
The simulation and tomato examples adapt their Metropolis covariances during
warmup and then freeze them. In Hagelloch we keep the proposal widths fixed
and check the effect of that decision on the sampled histories.

In the SIR transmission network example, try `SIRTimeGibbs()` for
individual dates. The saved run adds linked shifts and 100 attempts per
sweep to reverse a transmission. These updates require an SIR TN-ILM
with bounded observation delays, no network prior and time-independent,
finite, nonnegative rates for all possible pairs.

To switch from slice sampling to Metropolis, set `use_slice = false` in the
phylogeny notebook. Restart the kernel and rerun with the same seeds.
For a smaller example in the same environment, run the following from
the repository root.

```sh
julia --project=docs -e 'include("examples/PhyloILM SIR Simulation/slice_risk.jl"); display(summary(slice_example(); burnin=101))'
```

In your own fit, include `slice_risk.jl` and pass
`risk_update=slice_risk_update(widths)` to `iterate!`. Choose one positive
width per risk parameter in natural units, or one common width. For
PhyloILMs also pass `split_parameters=true`. With distributed chains,
load the adapter on each worker.

## Compare fits

The dashed line marks the end of warmup. Plotting uses a subset of sweeps.
Diagnostics use **every** retained draw. Row 1 holds the initial state, so
after `b` warmup sweeps start at row `b + 2` or use `summary(mcmc; burnin=b + 1)`.
To check a different date, duration or parent, add a scalar function to
`series` using `by_draw`. Keep one column per chain.

[MCMCDiagnosticTools.jl](https://turinglang.org/MCMCDiagnosticTools.jl/stable/)
computes rank-normalized split R̂, bulk and tail effective sample sizes
and Monte Carlo standard errors. [Vehtari et al.](https://arxiv.org/abs/1903.08008)
explain why to check the tails as well as the centre. The credible
interval describes posterior uncertainty. The MCSE column describes
uncertainty in our estimate of the mean due to finite simulation. Inspect
individual histories even when the risk traces overlap.

For chains that agree, compare effective samples per second for the
quantity you care about. Keep the data and starting points fixed. The
notebooks time initialization and sampling separately across four serial
chains. Sampling includes warmup. Both timers can include compilation,
so run each method once to compile it before comparing timings.
