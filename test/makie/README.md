# How to check the figures

Begin with [the numerical answers](../../docs/examples/questions/answers.jl).
The [posterior guide](../../docs/src/posterior.md) uses those histories.
In the first history B caused A's second episode. In the second that episode
never occurred. In the third it came from outside. A source panel must
therefore show one half among the two histories with an episode and one
third across all three histories. The [gallery](../../docs/src/gallery.md)
uses the full notebook fits.

## Run the checks

Run these commands from the repository root in separate Julia processes.
The figure project uses Makie 0.24 and CairoMakie 0.15. The reference run
used Makie 0.24.17 and CairoMakie 0.15.17.

```sh
export JULIA_LOAD_PATH='@:@stdlib'
julia --project=test/makie -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
PATHOGEN_IMPORT_ORDER=core julia --project=test/makie test/makie/runtests.jl
PATHOGEN_IMPORT_ORDER=graphics julia --project=test/makie test/makie/runtests.jl
```

| Environment | What to expect |
| --- | --- |
| Numerical project alone | A two-person fit runs without a graphics backend. The Makie extension is absent. |
| Julia 1.10, Pathogen first | Loading CairoMakie activates the extension. |
| Stable Julia, CairoMakie first | Loading Pathogen activates the same extension. |

The [workflow](../../.github/workflows/figures.yml) checks the numerical
installation before adding graphics. The isolated numerical manifest
contains no Makie, CairoMakie, Plots, GR, OnlineStats or OnlineStatsBase.
PhyloTrees still uses RecipesBase. Pathogen defines no recipes and has no
direct dependency on RecipesBase.

## Read the output

The tests compare values, dates, units and labels before checking pixels.
The linked panels use one complete history. Moving the controls must leave
the posterior summary unchanged. The same layout is saved as PNG, SVG and
PDF. Circle outlines, labels and line styles provide cues alongside colour.
Numerical tables in the gallery provide a text alternative.

The two plain-text PGM images record a 40 by 24 grid of average brightness
for narrow and wide count plots using the bundled TeX Gyre Heros fonts.
This catches layout changes while allowing small differences in rendering.
Inspect any difference against the separate check for masses of 25%, 50%
and 25%. A bar at the mean of one introduction would hide the other two
possibilities.

For an intentional change, inspect both figures, then regenerate the
references with `PATHOGEN_UPDATE_REFERENCES=true` on one test invocation.
Review the differences and run the tests once more with that flag unset.
