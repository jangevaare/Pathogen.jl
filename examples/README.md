# Run the Pathogen.jl notebooks

Use a checkout of this repository, Julia 1.11 or later, and Jupyter with a
Julia kernel. The examples use Julia's `[sources]` setting to load Pathogen
from the parent directory. This lets you try the code in your checkout before
it appears in the Julia registry. The notebook environment is separate from
the package's own dependencies.

## Set up once

From the root of the checkout, run

```sh
julia --project=examples -e 'using Pkg; Pkg.instantiate()'
```

This installs the notebook dependencies, including IJulia. If you already use
Jupyter, make sure its `jupyter` command is on your path during setup.
The first run can take a few minutes while Julia compiles the packages.

## Run an example

1. Open one of the [four notebooks](../README.md#example-notebooks) in Jupyter.
   If you use JupyterLab, you can start it with `jupyter lab examples` from
   the root of the checkout.
2. Choose the Julia kernel that matches your installation. The notebooks were
   tested with Julia 1.13.5. Start the kernel in the notebook's own directory,
   which is Jupyter's default.
3. Restart the kernel and run all cells in order. The first code cell activates
   the example environment and prints the Julia and Pathogen versions.

The notebooks read their input files from this repository. They create their
own results, so you can start with a fresh checkout without saved chains.
Each notebook writes figures and any other generated files to its own
`output/` directory. Running it again replaces those files and leaves the
original illustrations alone.

## Choose the run length

The default `full_run = false` uses 500 initialization attempts and 100
iterations. The two simulations produce 11 animation frames. Use this short
run to check the code and plots. It is too short to draw scientific conclusions.

To use the original run lengths, set `full_run = true` in the first code cell
and restart the notebook from the beginning. These runs can take much longer.

| Example | Initialization attempts | Iterations |
| --- | ---: | ---: |
| SIR with a transmission network | 50,000 | 50,000 |
| SIR with a phylogenetic model | 5,000 | 5,000 |
| Hagelloch measles | 100,000 | 200,000 |
| Tomato spotted wilt virus | 50,000 | 50,000 |

Each notebook creates a seeded random number generator. Results can vary
between Julia and package versions. The SIR transmission network example
allows the first observation delay to start at zero so that a simulated
interval shorter than half a time unit has a valid observation window.
