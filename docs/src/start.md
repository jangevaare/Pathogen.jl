# Your first outbreak

Start with one negative test. Work out the answer by hand, then check
the software against it. Add a second person when you can explain the
first result.

## Set up Julia

Use Julia 1.13 or later for the complete guide. If you have Git, run
these commands in a terminal.

```sh
git clone https://github.com/jangevaare/Pathogen.jl.git
cd Pathogen.jl
```

If [the 0.6 changes](https://github.com/jangevaare/Pathogen.jl/pull/70)
are still under review, run `git switch consolidate-pathogen-v0.6`
before installing dependencies.

You can also download the ZIP from the green **Code** button on the chosen
branch, extract it and open a terminal in the folder containing
`Project.toml`, `src/` and `docs/`. This is the repository root.

For just this page, the core package and Julia’s built-in random number
generator are enough. Install the dependencies once, then open Julia.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=.
```

For the plots, notebooks and comparisons across Julia versions, use
[the documentation project](examples.md). The two fractions we will
calculate stay the same across versions. Individual random draws can
differ. Use `StableRNGs` and save the input data when comparing runs.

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
using Pathogen, Random, DataFrames
T = log(4.0)
people = Population(DataFrame(name=["A"]))
visit = VisitSchedule([(1, T)]; sensitivity=0.8, specificity=0.9)
model = ILM(people, SIS(0.5, 0.5);
            initial=[:S], window=(0.0, T), observations=visit)
records = HistoryObservations(model, [false])
nothing # hide
```

The first row of the population table is person 1. The visit `(1, T)`
selects that person at time `T`. The observed value `false`
means a **negative**. By default the person's history is unknown.
Both rates and both test properties are fixed. A missed visit has
a different meaning, which we will check below.

## Fit several possible histories

**Markov chain Monte Carlo** (MCMC) generates a sequence of related draws.
We start four separate sequences, or **chains**. A plan combines the moves
used to generate histories with a way of estimating each quantity. It can
average over one person's possible paths when the model allows it.
`EverInfected(1)` asks about acquisition at any point in follow-up.
`InfectiousAt(1, T)` asks about the state at the visit.

```@example firstfit
problem = InferenceProblem(records)
questions = (EverInfected(1), InfectiousAt(1, T))
plan = recommend(MersenneTwister(313), problem, questions...;
                 chains=4, pilot=(refine=1, warmup=4, sweeps=8, batches=2))
```

A **sweep** applies the updates in that plan. Use `infer` to run four
chains for 100 warmup sweeps followed by 500 production sweeps each.
It saves the starting state and the production draws. The default
`burnin=1` skips the starting state.

```@example firstfit
rng = MersenneTwister(314)
fit = infer(rng, problem, plan; warmup=100, sweeps=500)
answers = posterior_estimates(fit)
for (row, exact) in zip(eachrow(answers), (5/17, 2/17))
    if row.estimator === :conditional
        @assert row.estimate ≈ exact
    end
end
answers
```

The estimates appear in the same order as the questions. Here the
conditional calculation averages over the only unknown person's
possible histories. It gives the exact answer on every draw. A constant
estimate is expected **in this example**. A sampled state that never
changes needs investigation. Check that the chains actually explore both
empty and nonempty histories.

```@example firstfit
samples = history_draws(fit, 1)
checks = DataFrame(chain=Int[], draws=Int[], ever=Int[], final=Int[], switches=Int[])
for rows in groupby(samples, :chain)
    status = rows.acquired
    changes = count(status[2:end] .!= status[1:end-1])
    push!(checks, (first(rows.chain), nrow(rows), count(status),
                   count(rows.infectious), changes))
end
@assert all(checks.switches .> 0)
checks
```

Read one chain per row. Divide `ever` or `final` by `draws` to estimate
the chance of any infection or the chance of being infectious at the
visit. These fractions vary because we sampled histories. `switches`
counts changes between draws with an infection and draws without one.
If two chains always said yes and two always said no, the pooled answer
would be 50% with **zero** switches in every chain. Here each chain
should switch many times. This short check cannot tell us how well a
more complex analysis will work.

## Check one possible history

Take the last draw of the first chain. Its `state` holds one possible
history. Use `logtarget` to check the score against the model and records.

```@example firstfit
draw = first(fit.markov_chains).current
score = logtarget(fit, draw.state; components=true).components
@assert score ≈ draw.components
@assert logtarget(fit, draw.state) ≈ sum(score)
(at_visit=state_at(draw.history, 1, T), observation=score.observation)
```

If the person was susceptible at the visit, the negative test contributes
`log(0.9)`. If they were infectious, it contributes `log(0.2)`. Both
histories can explain the observed result. The [sampler illustrations](sampling.md)
show how a change in one person's history can affect other scores too.

## What if the visit was missed?

Suppose A missed the visit because the clinic was closed. Assume
attendance tells us nothing about infection. Set `missed=[true]` to
specify the known attendance pattern and use `missing` for the result.

```@example firstfit
closed = VisitSchedule([(1, T)]; sensitivity=0.8, specificity=0.9,
                       missed=[true])
no_test = MCMC(model, closed, [missing])
start!(rng, no_test; initializer=GuidedStart())
result = conditional_status(no_test, 1; burnin=0)
@assert result.ever ≈ 1/2 && result.infectious ≈ 3/8
(ever=result.ever, infectious=result.infectious)
```

We are back to the chances before testing. With only one person
and fixed rates, `conditional_status` integrates over **all** the
unknown history. That is why we can compute the answer even at
initialization (`burnin=0`). In a larger study the same calculation
conditions on other people's histories. Average over their fitted
draws after warmup. If illness itself can affect attendance, use
an [observation model](surveillance.md) that accounts for it.

## Simulate new observations

The same model and visit schedule can generate a new dataset. Changing
the random seed changes the realization. Use the simulated history only
to check the fit afterwards.

```@example firstfit
data_rng = MersenneTwister(618)
simulation = simulate!(data_rng, Simulation(model))
observed = observe(data_rng, simulation)
new_fit = MCMC(observed)
observed.data
```

An observation at a single instant cannot distinguish every possible
earlier path. Uncertain rates or test sensitivity would add uncertainty.
To see how a neighbour's history changes the result, work through
[the interacting calculation](estimation.md). To simulate several
visits and withhold one person's status, run the
[SIS notebook](../examples/sis/sis.ipynb).
