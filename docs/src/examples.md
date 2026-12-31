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
| [Daily onset counts](../examples/onsets/onsets.ipynb) | Can the fitted model reproduce both a large peak and an empty final day? |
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

The full Hagelloch and greenhouse studies first compare four schedules
in parallel. The daily onset study compares two. Each then runs four
chains with the selected plan. To use four cores, close the previous
session and start JupyterLab with the following settings. Run one full
study at a time to limit memory use. With one Julia thread, both stages
run in sequence.

```sh
JULIA_NUM_THREADS=4,0 OPENBLAS_NUM_THREADS=1 PATHOGEN_FULL_RUN=true jupyter lab
```

Check the setup cell for `threaded = true`. The examples use separate
seeds for planning and fitting. A new pilot can select another plan when
timings change.

## Run from a Julia process

After installing the packages, you can also run the same cells from the
repository root without starting Jupyter. The runner prints progress,
posterior estimates and update diagnostics. Replace `sis` with the file
name of another notebook, omitting the `.ipynb` extension.

```sh
julia --project=docs test/notebooks.jl sis
OPENBLAS_NUM_THREADS=1 PATHOGEN_FULL_RUN=true julia --threads=4,0 --project=docs test/notebooks.jl hagelloch figures
```

The optional final argument names a directory for the Makie figures. The
second command writes PNG files to `figures/` using the same fit as the
printed estimates. Each filename matches a notebook cell identifier.

For daily onsets, Hagelloch and the greenhouse, the runner checks each
saved date against its bounds and every sampled parent against its
infectious period. It recomputes the log score at the first, middle and
last retained draw of each chain. In full mode it reports effective
sample sizes and agreement between chains for all free dates, midpoint
states and common sampled links. In the staff study the midpoint state
records whether symptoms began by noon on the reported day.
See [date and rate updates](operators.md) for how a pass works.

The **Full notebook runs** workflow on GitHub runs all eight studies
only when started manually. It saves the logs, figures and Julia
manifest for each study. Pull requests run the short versions.

## Read the estimates

Follow the [first study](first-study.md) to see how `recommend` compares
updates on short pilot chains and `infer` applies the resulting plan.
A pilot can help choose updates but cannot establish that the production
chains agree. Check [diagnostics](diagnostics.md) for each quantity you
plan to report. Keep the Julia version, `docs/Manifest.toml`, random seeds
and selected plan with your results.

## Do the full chains agree?

These checks accompany the figures in [Hagelloch](../examples/hagelloch/hagelloch.ipynb)
and the [greenhouse](../examples/tomato/tomato.ipynb). Both runs used Julia
1.13.5 with four Julia threads and one BLAS thread. Each pilot ran four
chains with 64 warmup sweeps, then measured batches of 16 sweeps per chain.
The pilots compared two and six rate updates with each of two ways to
visit the dates. Every candidate visited every free date in each sweep.

Both pilots selected `:case_pass` with six rate updates per sweep.

- **Hagelloch** used seeds 4320 and 4321 for planning and fitting.
  After eight batches the pilot chose sampled links for child 3 and
  averaged counts for introductions.
- **The greenhouse** used seeds 620 and 621. After 16 batches the pilot
  chose to average over sources and integrate over plant 1’s acquisition
  date to estimate the probability of being infectious on day 49,
  halfway between the inspections on days 42 and 56.

The table covers the **40,000 retained draws** per study. Each row gives
the smallest bulk effective sample size (ESS), smallest tail ESS for
continuous quantities and largest rank-normalized split R̂ in that group.
These extremes can belong to different quantities.

| Study | Group | Count | Min bulk ESS | Min tail ESS | Max R̂ |
| --- | --- | ---: | ---: | ---: | ---: |
| Hagelloch | Questions | 11 | 4,478 | 6,329 | 1.00068 |
| Hagelloch | Dates | 564 | 2,514 | 2,208 | 1.00360 |
| Hagelloch | Midpoint states | 188 | 4,536 | — | 1.00141 |
| Hagelloch | Common links | 710 | 3,533 | — | 1.00172 |
| Greenhouse | Questions | 5 | 27,943 | 33,113 | 1.00006 |
| Greenhouse | Dates | 314 | 12,888 | 10,768 | 1.00068 |
| Greenhouse | Midpoint states | 314 | 18,375 | — | 1.00035 |

The questions include every fitted parameter. Midpoint states record
whether each case was infectious halfway through its onset window.
Common links appeared in 5% to 95% of sampled networks. For 185 children,
each chain changed the assigned source at least once. The other three
had to be introductions. The greenhouse model averages over sources
without retaining a network.

The full runner flags ESS below 400 or R̂ at or above 1.01. Passing
these checks does not establish convergence for rare links or justify
the assumptions about case detection and reporting delays.

### Does the date update change the answer?

We repeated each full fit with the other date update, keeping the proposal
width, link estimator and chain lengths fixed. The first row for each study
uses the pilot's choice. For the second row the planning and fitting seeds
were 4490 and 4491 for Hagelloch, 732 and 733 for the greenhouse.

- For **child 3**, read the mean acquisition day, probability of being
  infectious on day 27.5 and probability that child 1 was the source.
- For **plant 1**, read the same quantities for day 49 and plant 2.

| Study | Date update | Mean day | Infectious | Source | Min bulk ESS across questions |
| --- | --- | ---: | ---: | ---: | ---: |
| Hagelloch | Average over sources | 21.33 | 31.78% | 68.31% | 4,478 |
| Hagelloch | Hold links fixed | 21.37 | 31.25% | 68.33% | 6,006 |
| Greenhouse | Average over sources | 48.93 | 50.70% | 15.26% | 27,943 |
| Greenhouse | Hold links fixed | 48.96 | 50.69% | 15.25% | 24,153 |

In the greenhouse model the second update draws temporary links and
holds them fixed while moving the dates. Both updates average the
source probabilities over all possible links when answering the question
about plant 2.

Both updates gave similar answers. Across all 16 questions, the largest
difference between posterior means was 1.36 times the combined Monte Carlo
standard error. For independent fits, combine those errors by taking the
square root of the sum of their squares. A pilot considers computing time
as well as precision, so its choice can vary between machines.

The pilot monitored one specific link, from child 1 to child 3.
Other links can mix more slowly. With the family dates,
child 184 was the sampled source for child 19 in **39.81%** of histories
when averaging over sources in the date update, and **45.27%** when
holding the links fixed. The corresponding effective sample sizes for
this indicator were **7,230** and **860**. Switching the assigned source
can require a large change to the acquisition date. If this link matters, include
`InfectedBy(19, 184)` in the pilot and check its own chains.

We repeated each date update six times with fresh seeds, pilot-tuned
proposal widths and six rate passes. The mean estimates were **41.72%**
when averaging over sources and **41.91%** when holding links fixed.
The standard deviations across fits were **0.68** and **1.85** percentage
points, respectively. The averages were close, but holding links fixed
gave less consistent answers across runs.

### Do the six disputed Hagelloch dates matter?

The [original tables](datasets.md#Six-conflicting-symptom-dates) disagree
about six prodromes. We repeated the full fit with `use_chronology = true`,
holding the priors, date update, rate passes and estimators fixed. We
used seeds 4650 and 4651 for planning and fitting.

| Quantity | Family tables | Chronological table |
| --- | ---: | ---: |
| Probability that child 1 infected child 3 | 68.31% | 68.57% |
| Mean acquisition day of child 3 | 21.33 | 21.41 |
| Mean acquisition day of child 19 | 11.28 | 13.04 |
| Child 19 acquired infection by day 10.5 | 43.74% | 25.01% |
| Child 19 was infectious on day 20 | 50.61% | 20.19% |
| Probability that child 184 infected child 19 | 39.81% | 22.67% |
| Probability that child 181 infected child 19 | 31.09% | 35.95% |

The change in the first probability was 0.26 percentage points. The
combined Monte Carlo standard error was 0.55 percentage points.
Child 19 had the largest shift in mean acquisition day among all 188
children. Both 95% credible intervals for that date were about ten days
wide. The two most likely sources for child 19 also switched places.
Day 20 lies halfway through the overlap of the two infectious onset
windows. We used this common day so that both fits answer the same
question.

Across six further four-chain fits per reading, child 184 was the
sampled source for child 19 in **41.2%** of histories with the family
dates and **23.4%** with the chronological dates. The mean probability
that child 19 was infectious on day 20 changed from 51.9% to 20.0%.
Here we used six rate passes and `walk_scale=1.0` throughout, averaging
over sources in the date updates. For repeat `r` from 1 to 6 we used
independent seeds `91524730 + 101r + 7i`, with `i=1` for the family
tables and `i=2` for the chronological table.

![Posterior acquisition dates for all six disputed records. The solid and dashed steps compare the two readings. For child 19, the later peak gains probability as the earlier one loses it.](assets/prodrome-readings.png)

Each panel divides the range allowed by either record into 56 equal
intervals. Both curves use all 40,000 retained dates and the same
interval boundaries for that child. With the family dates, the mean
for child 19 falls in the valley between two likely periods. Comparing
the probability through day 10.5 shows how much weight shifts between
the two periods.

To check the first panel, run this after each full fit in the
[Hagelloch notebook](../examples/hagelloch/hagelloch.ipynb). Together
the two records allow acquisition from day 4 to day 17.

```julia
dates = posterior(fit, InfectionDate(19)).draws.value
edges = range(4, 17; length=57)
cumulative = [mean(dates .<= edge) for edge in edges[2:end]]
mass = diff([0.0; cumulative])
@assert sum(mass) ≈ 1
sum(mass[1:28])  # acquisition by day 10.5
```

## Build a local copy of this manual

```sh
OPENBLAS_NUM_THREADS=1 julia --project=docs docs/make.jl
```

Open `docs/build/index.html` to read the guide. Each analysis page links
to its downloadable notebook. The build renders the notebook text and
code without fitting the studies. It runs short Julia examples embedded
in the manual. Open `docs/build/atlas.html` for the standalone
[sampling presentation](../presentation.html), which also works offline.
