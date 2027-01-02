# Pathogen.jl
[![Zenodo archive, v0.4.13](https://zenodo.org/badge/DOI/10.5281/zenodo.5542627.svg)](https://zenodo.org/records/5542627)
[![Latest Release](https://img.shields.io/github/release/jangevaare/Pathogen.jl.svg)](https://github.com/jangevaare/Pathogen.jl/releases/latest)
[![License](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE.md)

[![test-lts](https://github.com/jangevaare/Pathogen.jl/actions/workflows/test-lts.yml/badge.svg)](https://github.com/jangevaare/Pathogen.jl/actions/workflows/test-lts.yml)
[![test-stable](https://github.com/jangevaare/Pathogen.jl/actions/workflows/test-stable.yml/badge.svg)](https://github.com/jangevaare/Pathogen.jl/actions/workflows/test-stable.yml)
[![test-nightly](https://github.com/jangevaare/Pathogen.jl/actions/workflows/test-nightly.yml/badge.svg)](https://github.com/jangevaare/Pathogen.jl/actions/workflows/test-nightly.yml)
[![codecov.io](https://codecov.io/github/jangevaare/Pathogen.jl/coverage.svg?branch=master)](https://codecov.io/github/jangevaare/Pathogen.jl?branch=master)

Pathogen.jl is a Julia package for simulating infectious disease
outbreaks and estimating what happened between observations. Follow
people, animals or plants through illness, recovery and reinfection.
Use a familiar course such as SIR or SEIR, or define your own states
and routes between them.

In the [Hagelloch measles study](docs/examples/hagelloch/hagelloch.ipynb),
could child 2 have infected child 3? The answer depends on when child 3
acquired infection. Read down each column to compare possible sources.
The last column averages over acquisition dates.

![The fitted model rules out child 2 through day 21. For acquisition after day 23, child 2 accounts for more than a third of the probability.](docs/src/assets/hagelloch-sources.png)

[Two people, three visits](docs/src/first-study.md) ·
[Choose an analysis](docs/src/decisions.md) ·
[Ask a posterior question](docs/src/questions.md) ·
[Run the examples](docs/src/examples.md) ·
[Migrate to 0.6](docs/src/migration.md)

| What do you want to learn? | Start with |
| --- | --- |
| Could there have been an infection between visits? | [SIS simulation and inference](docs/examples/sis/sis.ipynb) |
| How does the observation process affect the estimate? | [Severity, reporting delays and coverage](docs/examples/progression/progression.ipynb) |
| Who infected whom? | [Compare sources](docs/examples/attribution/attribution.ipynb) and [check who was infectious](docs/examples/sir/sir.ipynb) |
| What can dated sequences tell us? | [A phylodynamic fit](docs/examples/phylo/phylo.ipynb) |
| Why do the chains disagree about a cluster? | [Compare sources](docs/src/transmission-pilots.md), [exchange whole histories](docs/src/tempering.md) or [weigh alternative routes](docs/src/annealing.md) |
| Can a model reproduce both the peak and the quiet final day? | [Nine days of symptom onsets](docs/examples/onsets/onsets.ipynb) |
| Could a child have been infected by a housemate? | [Hagelloch measles](docs/examples/hagelloch/hagelloch.ipynb) |
| When did a plant acquire infection between inspections? | [Tomato spotted wilt virus](docs/examples/tomato/tomato.ipynb) |
| Is transmission slowing? | [Estimate reproduction through an outbreak](docs/src/reproduction.md) |

Choose `ILM` to fit individual histories and rates. Where a model
supplies individual contributions to infection risk, you can reconstruct
transmission afterwards. Choose `TNILM` to retain a network with each
draw, or `PhyloILM` to include dated genetic samples.

## Installation

At a Julia prompt, press `]` to enter package mode. Use `add Pathogen`
for the registered release or `add Pathogen#master` for the default
branch. For the **unreleased 0.6 interface** below, use this checkout.
The core supports Julia 1.10 and later 1.x releases. From the repository
root, run these commands in a terminal.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=.
```

## Did a negative test miss an infection?

A susceptible person can become infectious and then susceptible again.
Both transitions have rate 0.5 per day. The test at the end of follow-up
has 80% sensitivity and 90% specificity.

```julia
using Pathogen, Random, DataFrames

T = log(4.0)
people = Population(DataFrame(id=[1]))
visit = VisitSchedule([(1, T)]; sensitivity=0.8, specificity=0.9)
model = ILM(people, SIS(0.5, 0.5);
            initial=[:S], window=(0.0, T), observations=visit)
records = HistoryObservations(model, [false])
problem = InferenceProblem(records)
questions = (EverInfected(1), InfectiousAt(1, T))
plan = recommend(MersenneTwister(600), problem, questions...;
                 chains=4, pilot=(refine=1, warmup=4, sweeps=8, batches=2))
display(plan)
fit = infer(MersenneTwister(601), problem, plan; warmup=100, sweeps=500)
posterior_estimates(fit)
```

Given this negative test, the probability of **ever acquiring infection**
during follow-up is 5/17. The probability of **being infectious at the
visit** is 2/17. In this one-person example the plan can average over
all possible paths exactly. With several people the answers can depend
on when other people became ill.

Try the [repeated infections notebook](docs/examples/sis/sis.ipynb)
for an interacting example. See [how to choose updates](docs/src/choosing.md) and
[check their results](docs/src/diagnostics.md). For comparisons across
Julia versions use fixed inputs and stable random streams. Dependency
versions can affect individual draws.

## Read the illustrated manual

Use Julia 1.13 or later for the notebooks and manual. From the
repository root run

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
```

Open `docs/build/index.html`. The manual displays Makie figures from full
runs without repeating the long fits. Each [notebook](docs/src/examples.md)
contains its own data and code. The [plotting guide](docs/src/plotting.md)
shows how to read source probabilities by acquisition date, counts over
time and joint parameter distributions. To explore the sampling steps offline,
open `docs/build/atlas.html`. The manual includes
[the history of the sampling methods](docs/src/sampler-history.md),
[a worked likelihood calculation](docs/src/likelihood.md) and
[data sources and licences](docs/src/datasets.md).

## Citation

Justin Angevaare, Zeny Feng and Rob Deardon describe the
[transmission network model](https://doi.org/10.1016/j.sste.2021.100410)
and its [Julia implementation](https://doi.org/10.18637/jss.v104.i04)
in separate papers. For the software, cite the latter.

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
