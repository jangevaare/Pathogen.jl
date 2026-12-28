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
| [Recurrent infection](../examples/sis/sis.ipynb) | Could A have recovered between two negative tests? | Compare current infectiousness with the chance of ever acquiring infection. Check both against exact answers. |
| [Source attribution](../examples/attribution/attribution.ipynb) | Which route is most likely given two unordered dates? | Enumerate the alternatives and compare a marginal fit with one that retains links. |
| [Disease progression and reporting](../examples/progression/progression.ipynb) | How often will severe cases be reported? | Estimate severe illness twice. Only the second analysis estimates the reporting probability. |
| [SIR transmission network](../examples/sir/sir.ipynb) | Could the second person have infected the third? | Use symptom dates to bound acquisition times. Plan the rate and source analysis, then compare an external slice sampler. |
| [Dated specimens](../examples/phylo/phylo.ipynb) | Do matching specimens change the likely source? | Compare a measured MCMC plan and independently weighted particles with an exact calculation. |
| [Hagelloch measles](../examples/hagelloch/hagelloch.ipynb) | How much risk did household members share? | Distinguish a shared address from classroom contact and distance. Inspect agreement across chains. |
| [Tomato spotted wilt virus](../examples/tomato/tomato.ipynb) | What happened between inspections? | Bound acquisition dates by inspection intervals. Estimate how contact changes with distance. |

Each analysis page in the built manual links to its notebook file.
The [sampling presentation](../presentation.html) works without a Julia
kernel once the manual has been built.

## How the analyses are fitted

All seven primary analyses compare updates on private pilot chains, show the
decision and pass it to `infer`. The [shared helper](../examples/study_tools.jl)
sets the work budget and prints the comparison. The [first study](first-study.md)
shows both calls in full. Set `PATHOGEN_FULL_RUN=true` for the full study sizes.
A short run checks code and can easily leave the comparison inconclusive.
The [full study results](../../benchmark/v06/verification.md) include elapsed
time, precision and examples where chains still disagree. Do not use the
Hagelloch or greenhouse coefficients as field estimates.

| Files or lessons | Purpose |
| --- | --- |
| SIS visits, household swabs, contact weights, admissions, synthetic contacts, dates and parents, reproduction and surveillance | The fitted analyses use a measured recommendation. Some supply known valid starts for records with narrow constraints. |
| SIR slice update, panel schedules, the extension lesson and within-day exits | The main fit uses the pilot. A separate comparison or test holds a particular move fixed to illustrate it. |
| Genetic tempering, introductions and source blocks | Controlled comparisons deliberately vary the move, temperature or integration strategy. Their independent checks use exact probabilities when available. |
| Question gallery, transition illustrations and the planner grid | Chosen histories illustrate possibilities, individual proposal attempts or compatibility. The grid inspects the rules without fitting 64 studies. |
| Notification counts, voyages, sheep, household integration and simulation studies | Exact calculations, checks of support or simulated data do not require production draws. |
| Timing and likelihood benchmarks | Hold the scientific inputs and specified work fixed to compare costs. The recovery check uses measured planning on each replicate. |

A schedule comparison says nothing about agreement between inference families.
For the sequence example, each particle run draws its own weighted starting
population. Read the surviving lineage count alongside the particle weights.

## Run a study as a script

Use Julia 1.13 with the documentation environment for the worked studies.
Run these commands from the repository root.

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/examples/sis/first_study.jl
julia --project=docs test/examples.jl
```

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
| [Reproduction over time](reproduction.md) | [reproduction/uncertain.jl](../examples/reproduction/uncertain.jl) | Show intervals, gaps and incomplete follow-up |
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

The editable sources are Julia files in `docs/lessons`. Each notebook lives
beside its local data and helper functions. The following commands regenerate
the notebooks and install the Julia kernel for the documentation environment.

```sh
python docs/notebooks.py
python docs/notebooks.py --check
julia --project=docs -e 'using IJulia; IJulia.installkernel("Pathogen", "--project=" * dirname(Base.active_project()); specname="pathogen")'
jupyter execute --kernel_name=pathogen --timeout=1800 docs/examples/*/*.ipynb
```

## Understand the saved results

The checked-in notebooks contain no output. A short run checks the code using
100 sweeps or 48 particles. Set `PATHOGEN_FULL_RUN=true` before starting the
kernel for 10,000 sweeps or 4,096 particles. The school and greenhouse
lessons use subsets for the short check. Only full runs use the complete data.
Keep the project manifest, Julia version, seeds and diagnostics with any
results you report. Check convergence across independent runs and the
precision of each quantity before drawing scientific conclusions.

In the full school and greenhouse examples, four chains of 10,000 sweeps
each still disagreed. Treat the estimates as a demonstration of how to
recognize an unreliable run. The [verification notes](../../benchmark/v06/verification.md)
give the seeds, precision and chain diagnostics.

## Build a local copy of this manual

```sh
OPENBLAS_NUM_THREADS=1 julia --project=docs docs/make.jl
```

Open `docs/build/index.html` to read the guide. Share
`docs/build/atlas.html` for use on its own, including offline.
The file `docs/presentation.html` in a checkout is a template. The
build adds the data, controls and styling.
The build renders the saved notebooks without running their long fits.
It executes the shorter Julia examples embedded in the manual.
