# Run the examples

You can read the worked examples here without installing anything. To
change a model or use your own data, work from a local copy of the
repository. This keeps each notebook with its companion scripts and data.

## Pick a notebook

Start with the susceptible–infectious–susceptible (SIS) example to
infer an unknown infection history in a small population. Each of the
seven notebooks focuses on a different question.

| Example | Question | Approach |
| --- | --- | --- |
| [SIS simulation and inference](../examples/sis/sis.ipynb) | Did someone recover between negative tests? | Check two path samplers against exact probabilities and reconstruct possible sources. |
| [Source attribution](../examples/attribution/attribution.ipynb) | Which route is most likely given two unordered dates? | Enumerate the alternatives and compare a marginal fit with one that retains links. |
| [Disease progression and reporting](../examples/progression/progression.ipynb) | How often will severe cases be reported? | Follow two severity branches and inspect how coverage and delays change ascertainment. |
| [SIR transmission network](../examples/sir/sir.ipynb) | Which of two people was infected first? | Draw individual dates, shift linked infections and try reversing a transmission. |
| [SIR phylogeny](../examples/phylo/phylo.ipynb) | Do the chains agree on both dates and sequence evolution? | Split the risk and substitution steps, try slice sampling and use smaller batches of dates. |
| [Hagelloch measles](../examples/hagelloch/hagelloch.ipynb) | Did infection come from inside or outside the study? | Use different fixed proposal widths for seven risks and interpret the rate at observed distances. |
| [Tomato spotted wilt virus](../examples/tomato/tomato.ipynb) | What happened between inspections? | Tune the risk and date steps separately and sum over possible sources. |

Each analysis page in the built manual links to its notebook file.
The [sampling presentation](../presentation.html) works without a Julia
kernel once the manual has been built.

## Run the six original scripts

Start from the repository root with
`julia --project=. -e 'using Pkg; Pkg.instantiate()'`. The first three
scripts use the package environment. They need neither Jupyter nor saved
chains.

```sh
julia --project=. "docs/examples/sis/sis_visits.jl"
julia --project=. "docs/examples/attribution/attribution.jl"
julia --project=. "docs/examples/progression/severity_reports.jl"
```

- [SIS visits](../examples/sis/sis_visits.jl) starts with an exact negative-test calculation.
  It then simulates two interacting people, schedules tests and withholds
  one person's whole history. The first example uses forward path replacement
  and the interacting fit uses `ConditionalPath()`. Compare `p_acquired` with `p_infectious`,
  inspect conditional dates and sources and change the assumed sensitivity.
- [Attribution](../examples/attribution/attribution.jl) sums joint probabilities over the possible
  sources for two unordered infection dates. A conventional fit reconstructs
  sources after sampling. A TN fit retains them.
- [Severity reports](../examples/progression/severity_reports.jl) models detection, a reporting
  delay, late entry, gaps and suppression at recovery. Two short fits show
  how to fix ascertainment or give it an informative prior.

The remaining scripts use Julia 1.13 or later with plotting, data and
sampler dependencies in the documentation environment.

```sh
julia --project=docs -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
julia --project=docs "docs/examples/progression/custom_course.jl"
julia --project=docs "docs/examples/hagelloch/hagelloch_ilm.jl"
julia --project=docs -e 'include("docs/examples/phylo/slice_risk.jl"); display(summary(slice_example(); burnin=101))'
```

When comparing Julia versions, keep the input data fixed. To generate
the SIS visits with a separate stable stream, run this command after
instantiating the documentation environment.

```sh
julia --project=docs -e 'using StableRNGs; include("docs/examples/sis/sis_visits.jl"); sis_visits(; data_rng=StableRNG(618))'
```

The `data_rng` argument controls simulation and observation. The fit uses
its own streams. Even with a stable generator, a change to a sampling
algorithm can change the data. Save the realized visits, known paths and
initial states for an exact comparison. Compare estimates from different
samplers with the exact answers and their Monte Carlo errors.

The [nine-state example](../examples/progression/custom_course.jl) plots a simulated trajectory.
To save it from a headless session use
`GKSwstype=100 julia --project=docs -e 'include("docs/examples/progression/custom_course.jl"); savefig(custom_course(), "course.png")'`.
The [Hagelloch example](../examples/hagelloch/hagelloch_ilm.jl) keeps the notebook's individual
data, risks, observations and delay bounds and fits a conventional ILM.
The [slice example](../examples/phylo/slice_risk.jl) runs a one-pass source-aware SIR fit.
The [migration guide](migration.md) shows the corresponding calls
side by side. For a short automated check of all six scripts run
`GKSwstype=100 julia --project=docs test/examples.jl`.

The short check verifies execution. Use full runs to assess Monte Carlo
uncertainty, timing and agreement on case order.

## Try the comparisons

The additional examples use the same documentation environment. All
run from local data. R and its packages are optional and run separately.

| Exercise | Julia file | What you can check |
|:--|:--|:--|
| [Four people in an SIR outbreak](software.md) | [likelihood/sir.jl](../examples/likelihood/sir.jl) | Eight log likelihoods and a hand calculation |
| [Bighorn sheep](panels.md) | [sheep/visits.jl](../examples/sheep/visits.jl) | Infection and clearance between irregular tests |
| [Household pairs](panels.md) | [households/pairs.jl](../examples/households/pairs.jl) | Interacting paths against a small transition matrix |
| [Selecting outbreaks](voyages.md) | [voyages/voyages.jl](../examples/voyages/voyages.jl) | Compare two groups when publication depends on their counts |
| [Recorded hospital outcomes](endpoints.md) | [admissions/outcomes.jl](../examples/admissions/outcomes.jl) | Daily windows, competing exits and a check for changes with time in hospital |
| [Contact sensors](contacts.md) | [contacts/weights.jl](../examples/contacts/weights.jl) | How two plausible measures can change which source is most likely |
| [Household outbreak size](cokids.md) | [cokids/households.jl](../examples/cokids/households.jl) | How the duration of infectiousness affects final counts |
| [Constructed household covariates](endpoints.md) | [flu-watch/synthetic.jl](../examples/flu-watch/synthetic.jl) | How two invented household assignments can fit the same totals and reverse a group comparison |
| [Introductions in a daily series](reproduction.md) | [notifications/counts.jl](../examples/notifications/counts.jl) | What changes if we pool or exclude imported cases |
| [Changing contact rates](reproduction.md) | [reproduction/change.jl](../examples/reproduction/change.jl) | Daily and continuous-time reproduction estimates |
| [Plotting reproduction](plotting.md) | [reproduction/curves.jl](../examples/reproduction/curves.jl) | Show intervals, gaps and incomplete follow-up |
| [Uncertain dates and sources](reproduction.md) | [reproduction/uncertain.jl](../examples/reproduction/uncertain.jl) | Compare a fitted reproduction estimate to an integral by hand |
| [Two possible sources](reconstruction.md) | [dates-and-parents/two_sources.jl](../examples/dates-and-parents/two_sources.jl) | Tree likelihoods against a two-sample calculation |
| [Dated samples](reconstruction.md) | [dates-and-parents/reconstruct.jl](../examples/dates-and-parents/reconstruct.jl) | Acquisition dates and parents in a simulated outbreak |
| [Same introductions](reconstruction.md) | [dates-and-parents/link_check.jl](../examples/dates-and-parents/link_check.jl) | Average support for the simulated parents among trees with the same introductions |
| [One genealogy in two programs](genetics.md) | [dates-and-parents/trees.jl](../examples/dates-and-parents/trees.jl) | Write sample trees for a likelihood check in phangorn |
| [Two shared sources](tempering.md) | [dates-and-parents/competing_sources.jl](../examples/dates-and-parents/competing_sources.jl) | Compare four networks under two different exposure models |
| [An unsampled contact](annealing.md) | [sis/sequence_visits.jl](../examples/sis/sequence_visits.jl) | Check a transmission route with repeat infection against an independent calculation |
| [Multiple introductions](introductions.md) | [dates-and-parents/origins.jl](../examples/dates-and-parents/origins.jl) | Change two links and the clock. Check six trees by hand. |

For example, run `julia --project=docs docs/examples/sheep/visits.jl`.
The [data catalogue](datasets.md) records permissions, transformations
and the limitations of each example.

## Run a notebook

With Julia 1.13 or later, start in the repository root. In a Python
environment with JupyterLab, first check that `jupyter --version`
works in your terminal. Install a Julia kernel for this checkout so
Jupyter runs the examples with the right packages.

```sh
export JUPYTER="$(command -v jupyter)"
julia --project=docs -e '
  using Pkg
  Pkg.instantiate()
  using IJulia
  IJulia.installkernel("Pathogen", "--project=" * dirname(Base.active_project());
                       specname="pathogen")
'
jupyter lab docs/examples
```

Select the Pathogen kernel and run all cells in order. The notebooks
activate `docs/Project.toml`. Its `[sources]` entry loads the checkout
one level above. To refresh an older manifest, use `Pkg.resolve()`
before `Pkg.instantiate()`. See [the plot helpers](../figures.jl)
and the [slice sampling example](../examples/phylo/slice_risk.jl).

By default the four original analyses use 500 initialization attempts
and 100 sweeps per chain. SIS and attribution use several starting
paths. The reporting notebook first shows an analysis of known histories
and then hides them. Rerunning replaces displayed results in your
session and can write figures to `output/`. Save a copy to keep both.

For a short run without JupyterLab, use a Python virtual environment
with `nbclient` and `nbformat`. Install the kernel above, then run

```sh
PATHOGEN_FULL_RUN=false GKSwstype=100 OPENBLAS_NUM_THREADS=1 \
  jupyter execute --kernel_name=pathogen --timeout=1800 docs/examples/*/*.ipynb
```

This starts a fresh kernel for each notebook and leaves the saved
outputs intact. To run one notebook, replace the wildcard path with
a single file such as `docs/examples/sis/sis.ipynb`.

## Understand the saved results

For a full analysis start Jupyter with `PATHOGEN_FULL_RUN=true`. Run
one notebook at a time. The embedded results use Julia 1.13.5. The
four original case studies preserve their full 0.5 results. Additional
worked examples use 0.6. Cells that query the in-memory fits need a
rerun on your machine. Plot styles and random draws can differ from
the saved illustrations. Use fixed data when comparing versions.

The SIS and reporting notebooks show the complete
`recommend` → `infer` → `posterior_estimates` workflow. The other
notebooks also ask questions of existing fits. They keep explicit
schedules where the scientific comparison depends on the updates.
For example, the attribution analysis exchanges two known dates. Adding
a general path update would let the dates themselves change.

Check which rows were saved before discarding warmup. With `infer`,
the first row is initialization and the next saved rows are production
draws. The default `burnin=1` skips initialization. When a manual loop
also saved all warmup sweeps, use `burnin=warmup+1`. Displaying a new
plan for an existing fit changes neither its draws nor the moves that
produced them.

All counts below are **per chain**. The short reruns check execution.

| Example | Initialization attempts | Sweeps | Warmup | Retained draws |
| --- | ---: | ---: | ---: | ---: |
| SIS simulation and inference | Supplied paths | 21,000 | 1,000 | 20,000 |
| Disease progression with hidden histories | Guided | 3,000 | 500 | 2,500 |
| Source attribution | Supplied paths | 12,500 | 2,500 | 10,000 |
| SIR transmission network | 5,000 | 10,000 | 2,000 | 8,000 |
| SIR phylogeny | 5,000 | 5,000 | 1,000 | 4,000 |
| Recurrent samples in the phylogeny notebook | Guided | 3,000 | 500 | 2,500 |
| Hagelloch measles | 25,000 | 50,000 | 25,000 | 25,000 |
| Tomato spotted wilt virus | 12,500 | 12,500 | 2,500 | 10,000 |

## Try another update

To switch from slice sampling to Metropolis, set `use_slice = false` in the
phylogeny notebook. Restart the kernel and rerun with the same seeds.
For a smaller example in the same environment, run the following from
the repository root.

```sh
julia --project=docs -e 'include("docs/examples/phylo/slice_risk.jl"); display(summary(slice_example(); burnin=101))'
```

In your own fit, include `slice_risk.jl` and pass
`risk_update=slice_risk_update(widths)` to `iterate!`. Choose one positive
width per risk parameter in natural units, or one common width. For
PhyloILMs also pass `split_parameters=true`. With distributed chains,
load the adapter on each worker.

See [choosing updates](choosing.md) for epidemiological considerations
and [checking results](diagnostics.md) for comparing precision.

## Compare schedules and models

- [Extend an analysis](extensions.md) using pooled screens, a mixture of two date
  updates and a question about overlapping infectious periods.
- [Query the planner](../examples/plans/questions.jl) for an example with
  visits, optional known dates and sequence data.
- [Vary the study design](choosing.md) and try the
  [panel simulation](../examples/plans/panels.jl) with a different seed.
- [Use a renewal model](reproduction.md) to estimate reproduction at
  several times, or count recipients by infection date.
- [Compare Julia and R](software.md) on individual records, inspection
  panels, household counts and dated sequences.

## Build a local copy of this manual

```sh
GKSwstype=100 OPENBLAS_NUM_THREADS=1 julia --project=docs docs/make.jl
```

Open `docs/build/index.html` to read the guide. Share
`docs/build/atlas.html` for use on its own, including offline.
The file `docs/presentation.html` in a checkout is a template. The
build adds the data, controls and styling.
The build renders the saved notebooks without running their long fits.
It executes the shorter Julia examples embedded in the manual.
