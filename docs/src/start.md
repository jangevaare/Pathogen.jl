# Your first outbreak

Start with one negative test. Work out the answer by hand, then check
the software against it. Add a second person when you can explain the
first result.

## Set up Julia

Use Julia 1.13 or later for the complete guide. Download or clone the
[Pathogen.jl source](https://github.com/jangevaare/Pathogen.jl) for
version 0.6. Open a terminal in the folder containing `Project.toml`,
`src/` and `docs/`. This is the repository root. Run the following commands.

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs
```

The first command installs the packages needed by the examples. The
second starts a Julia session. The documentation environment loads the
local copy of Pathogen. See [how to run the examples](examples.md) for
notebooks and a lighter setup for the core package.

## Could a negative result hide an earlier infection?

We follow a susceptible person for ``T = \log(4)`` days. The time was
chosen to give a simple numerical check. Someone who acquires infection
becomes infectious immediately and becomes susceptible again on recovery.
The sequence **susceptible → infectious → susceptible** gives this
model its name, SIS.

Both changes have a **rate** of 0.5 per day. Under a constant rate of
0.5, the chance of waiting at least one day for the next change is
``\exp(-0.5)``, about 61%. If the rate persists, the mean wait is two days.

We do one test at the end. **Sensitivity** is the chance an infectious
person tests positive. **Specificity** is the chance a susceptible
person tests negative. Change the test in this figure, or drag the time
marker to see how a later result affects what we infer about earlier days.

```@raw html
<div class="pg-lab" data-activity="status"></div>
```

### Check the arithmetic

Before the test, half of those followed would still be waiting for their
first infection. For two equal rates of 0.5, the probability of being
infectious at time ``T`` is ``(1-\exp(-T))/2 = 3/8``. Another ``1/8``
are susceptible at the visit and have already recovered.

Imagine 80 people with independent copies of this process. The table
shows expected counts at the default test accuracy.

| State at the end | People | Chance of a negative | Negative results |
|:--|--:|--:|--:|
| Never infected | 40 | 90% | 36 |
| Susceptible again | 10 | 90% | 9 |
| Infectious | 30 | 20% | 6 |
| All | 80 | | 51 |

Focus on the 51 negative results. Among the people with those results,

- **15/51 = 5/17** had an infection at some point during follow-up. They
  include the nine who recovered.
- **6/51 = 2/17** are infectious at the visit.

The difference matters when deciding whether a negative result rules
out an earlier opportunity to transmit.

## Describe the population and observation

Run these Julia blocks in order. A name such as `:S` is a Julia symbol,
used here as a short label. The two numbers in `(0.0, T)` specify the
follow-up interval. In a conventional individual-level model (`ILM`),
we can supply the total rate without assigning a transmission source.

```@example firstfit
using Pathogen, StableRNGs
T = log(4.0)
people = Population(DataFrame(name=["A"]))
graph = DiseaseGraph(:SIS)
model = EpidemicModel(ILM, graph, people, [:S], (0.0, T),
                      (acquire=0.5, recover=0.5))
visit = VisitSchedule([(1, T)]; sensitivity=0.8, specificity=0.9)
fit = MCMC(model, visit, [false])
nothing # hide
```

The first row of the population table is person 1. The visit `(1, T)`
selects that person at time `T`. The observed value `false`
means a **negative**. A missed visit would use `missing` and a schedule
that explicitly declares it missed. By default the person's history is
unknown. Both rates and both test properties are fixed.

## Fit several possible histories

**Markov chain Monte Carlo** (MCMC) generates a sequence of related draws.
We start four separate sequences, or **chains**. A plan combines the moves
used to generate histories with a way of estimating each quantity. It can
average over one person's possible paths when the model allows it.
`:ever` asks about acquisition at any point in follow-up. `:infectious`
asks about the state at the end.

```@example firstfit
rng = StableRNG(314)
start!(rng, fit, 4; initializer=GuidedStart())
plan = sampling_plan(fit, InferenceQuestion(:ever, 1),
                     InferenceQuestion(:infectious, 1))
```

A **sweep** applies the updates in that plan. Let the chains run for
100 sweeps before keeping results from the next 500. The initial state
is saved as row 1. For this run `burnin=101` skips that row and the first
100 sweeps.

```@example firstfit
iterate!(fit, 600, plan)
answers = posterior_estimates(fit, plan; burnin=101)
@assert answers.estimate ≈ [5/17, 2/17]
answers
```

The estimates appear in the same order as the questions. Here the
conditional calculation averages over the only unknown person's
possible histories. It gives the exact answer on every draw. A constant
estimate is expected **in this example**. A sampled state that never
changes needs investigation. Check that the chains actually explore both
empty and nonempty histories.

```@example firstfit
samples = history_draws(fit, 1; burnin=101)
@assert any(samples.acquired) && !all(samples.acquired)
(count(samples.acquired), count(samples.infectious), nrow(samples))
```

The three numbers count draws with an acquisition, draws infectious at
the last visit, and all retained draws. Ratios based on these counts
have simulation error. The short run is a teaching check.

## Simulate new observations

The same model and visit schedule can generate a new dataset. Changing
the random seed changes the realization. Use the simulated history only
to check the fit afterwards.

```@example firstfit
data_rng = StableRNG(618)
simulation = simulate!(data_rng, Simulation(model))
observed = observe(data_rng, simulation, visit)
new_fit = MCMC(observed)
observed.data
```

An observation at a single instant cannot distinguish every possible
earlier path. Uncertain rates or test sensitivity would add uncertainty.
To see how a neighbour's history changes the result, work through
[the interacting calculation](estimation.md). To simulate several
visits and withhold one person's status, run the
[SIS notebook](../examples/sis/sis.ipynb).
