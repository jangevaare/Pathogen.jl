# Read or run the Pathogen.jl notebooks

Open any of the [four notebooks](../README.md#example-notebooks) to see its
saved results without starting Julia. The figures, animations and tables
are embedded in the notebooks. If a viewer shows only a still frame, open
the notebook in Jupyter or view the `epianimation.gif` in its directory.

## Choose a run length

The saved outputs come from full local runs with Julia 1.13.5 and Pathogen
0.5.0. Each notebook uses one seeded random number generator. Results can
vary with Julia and package versions.

| Example | Initialization attempts | Iterations | Retained draws |
| --- | ---: | ---: | ---: |
| SIR with a transmission network | 50,000 | 50,000 | 2,001 |
| SIR with a phylogenetic model | 5,000 | 5,000 | 201 |
| Hagelloch measles | 100,000 | 200,000 | 2,001 |
| Tomato spotted wilt virus | 50,000 | 50,000 | 2,001 |

### Quick check

By default, rerunning a notebook uses 500 initialization
attempts and 100 iterations. Each SIR animation has 11 frames in this mode.
The short run checks the code and plots. Some traces can stay flat, so use
the full run to study the results. GitHub Actions explicitly sets
`PATHOGEN_FULL_RUN=false` for the short check.

### Full run

Set `full_run = true` in the first code cell or start Jupyter
with `PATHOGEN_FULL_RUN=true`. Run one notebook at a time locally. Full runs
can take much longer and use more memory. Both full SIR animations have
201 frames.

### Trying conditional dates in the SIR transmission network notebook

To let each infection and removal time move separately, replace the
`iterate!` call after `start!` with

```julia
move = SIRTimeGibbs(link_rate=1.0, reversals=100)
sampling_s = @elapsed iterate!(rng, mcmc, iterations, move; adapt_until=burnin)
```

This also moves linked infections together when the parent-to-child rate
is at least one per unit of time. The 100 reversal attempts per sweep
let parents and children exchange dates when the observations allow
both orderings. These settings are specific to this example. Use
`SIRTimeGibbs()` for individual updates alone. These updates
require an SIR TN-ILM with bounded delays and no network prior. Compare
infection dates across independently initialized chains as well as risk
parameters. The saved notebook uses the original batched update.

### Trying a different risk sampler

[The slice example](slice_risk.jl) replaces just the risk update with
stepping-out slice sampling in random coordinate order. To run it in a
temporary environment, start a recent Julia from the repository root.

```julia
using Pkg
Pkg.activate(; temp=true)
Pkg.develop(path=".")
Pkg.add(["AbstractMCMC", "LogDensityProblems", "SliceSampling"])
include("examples/slice_risk.jl")
fit = slice_example()
summary(fit; burnin=101)  # Skip the initial state and 100 sweeps.
```

For an existing fit, pass `risk_update=slice_risk_update(width)` to
`iterate!`. Choose a positive width per risk parameter in natural units,
or one width for all of them. For PhyloILMs also pass `split_parameters=true`.
Load the adapter and its packages on every worker for distributed chains.

## Set up once

Use the current stable Julia release and Jupyter with a Julia kernel.
From the root of this repository, run

```sh
julia --project=examples -e 'using Pkg; Pkg.instantiate()'
```

This installs the example dependencies, including IJulia. If you already
use Jupyter, make sure `jupyter` is on your path during setup. The first
run can take a few minutes while Julia compiles packages.

The examples use a separate environment. Its `[sources]` entry loads
Pathogen from the parent directory so the notebooks use the code in this
checkout. Keep the notebook directories together with [figures.jl](figures.jl),
which supplies the common plot layouts and colours.

## Run a notebook

1. Start JupyterLab from the repository root with `jupyter lab examples`.
2. Open a notebook and select the Julia kernel for your installation. Use
   the notebook’s own directory as the working directory, which is the default.
3. Choose the run length, restart the kernel and run all cells in order.
   Check the Julia version, Pathogen version and iteration count in the
   first output. The sampler cell reports initialization and sampling time
   in seconds, including any Julia compilation during those calls.

Rerunning replaces the displayed outputs in your session. Save a copy if
you want to keep your rerun alongside the original. Each notebook reads its
own inputs and writes generated files to its local `output/` directory.
No saved chain is required. Rerunning leaves the illustrations in the
repository untouched.

## Read the figures

The trace includes burn-in. The dashed line shows where the retained part
of the chain begins. Each count band shows the middle 95% of the retained
values at that time. The dark steps are recorded or simulated counts.
Darker lines in a posterior network indicate links that appeared in more
draws. A single trace or interval does not establish convergence.

In the SIR transmission network example, the first observation delay can
start at zero. This allows a valid observation window when a simulated
interval is shorter than half a time unit.
