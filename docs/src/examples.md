# Run the examples

Each notebook contains the Julia code, data and Makie plotting calls for
one analysis. You can move the single `.ipynb` file to a new directory
and run it there with the same Julia environment. The illustrated manual
shows selected figures from full runs so you can follow the analysis
without fitting it. The [data catalogue](datasets.md) records where the
observations came from and how they were prepared.

## Pick a notebook

Start with the two people in the first example. Both test results for A
are negative. A could still have acquired the infection and recovered
between visits. The notebook checks two different probabilities against
a calculation that considers every possible history.

| Notebook | Question to investigate |
| --- | --- |
| [Repeated infections](../examples/sis/sis.ipynb) | How does the chance that A was ever infected differ from the chance that A is infectious at the final visit? |
| [Severity and reporting](../examples/progression/progression.ipynb) | How does uncertainty about reporting affect the estimated frequency of severe illness? |
| [Source attribution](../examples/attribution/attribution.ipynb) | Which transmission routes remain plausible when the order of two cases is unknown? |
| [Transmission networks](../examples/sir/sir.ipynb) | Do the symptom dates distinguish the two possible sources of the third case? |
| [Dated specimens](../examples/phylo/phylo.ipynb) | How much does a matching sequence change the evidence for an unsampled intermediary? |
| [Hagelloch measles](../examples/hagelloch/hagelloch.ipynb) | Could child 1 have infected child 3, given their symptom dates and the other possible sources? |
| [Greenhouse inspections](../examples/tomato/tomato.ipynb) | When did plant 1 acquire tomato spotted wilt virus (TSWV), and how likely is plant 2 as its source? |

## Run a notebook

With Julia 1.13 and JupyterLab installed, run these commands from the
repository root. The first command installs the packages listed in
`docs/Project.toml`. The second registers a Julia kernel that uses that
environment wherever you open the notebook.

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs -e 'using IJulia; IJulia.installkernel("Pathogen", "--project=" * dirname(Base.active_project()); specname="pathogen")'
jupyter lab docs/examples/sis/sis.ipynb
```

Choose the **Pathogen** kernel and run all cells in order. The notebooks
are stored without outputs. The default short run checks that the analysis
and figures work. For Hagelloch and the greenhouse it uses only part of
the data.

For a full study, set `full = true` in the first code cell or start a new
JupyterLab session with `PATHOGEN_FULL_RUN=true` in its environment. Restart
the kernel and run all cells. Each of four chains discards 2,500 warmup
sweeps and retains 10,000 draws. A full fit can take an hour or more.

## Run from a Julia process

After installing the packages, you can also run the same cells from the
repository root without starting Jupyter. The runner prints progress,
posterior estimates and update diagnostics. Replace `sis` with the file
name of another notebook, omitting the `.ipynb` extension.

```sh
julia --project=docs test/notebooks.jl sis
PATHOGEN_FULL_RUN=true julia --project=docs test/notebooks.jl hagelloch figures
```

The optional final argument names a directory for the Makie figures. The
second command writes PNG files to `figures/` using the same fit as the
printed estimates. Each filename matches a notebook cell identifier.

For the two real studies, the runner also checks every saved date against
its bounds and every sampled parent against its infectious period. It
recomputes the log score at the first, middle and last retained draw of
each chain. In full mode it reports effective sample sizes and agreement
between chains for all free dates, midpoint infectious states and common
sampled links. See [date and rate updates](operators.md) for how a pass
through the cases works.

## Read the estimates

Follow the [first study](first-study.md) to see how `recommend` compares
updates on short pilot chains and `infer` applies the resulting plan.
A pilot can help choose updates but cannot establish that the production
chains agree. Check [diagnostics](diagnostics.md) for each quantity you
plan to report. Keep the Julia version, `docs/Manifest.toml`, random seeds
and selected plan with your results.

## Build a local copy of this manual

```sh
OPENBLAS_NUM_THREADS=1 julia --project=docs docs/make.jl
```

Open `docs/build/index.html` to read the guide. Each analysis page links
to its downloadable notebook. The build renders the notebook text and
code without fitting the studies. It runs short Julia examples embedded
in the manual. Open `docs/build/atlas.html` for the standalone
[sampling presentation](../presentation.html), which also works offline.
