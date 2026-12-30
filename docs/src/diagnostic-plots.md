# Did the sampler move, and does the model reproduce the records?

Person A was infectious at entry. Person B became infected at time 0.75.
Given those histories, A contributes a rate of 1 and outside sources
contribute 0.5. The chance that A infected B is **two thirds**. A saved
outbreak can have either source, even though the probability stays the
same across draws.

Keeping the dates fixed gives us a way to check how well a short
run recovers a known probability.

```@example diagnostic_plots
using Pathogen, DataFrames, Distributions, Random, CairoMakie
CairoMakie.activate!(type="svg")

people = Population(DataFrame(name=["A", "B"]))
disease = SIS(SourceRates(0.5, [0.0 1.0; 1.0 0.0]), 0.5)
visits = VisitSchedule([(1, 0.25), (1, 0.5), (2, 1.0)];
                       missed=[false, true, false],
                       sensitivity=0.8, specificity=0.9)
model = TNILM(people, disease; initial=[:I, :S], window=(0.0, 1.0),
              observations=visits)
records = HistoryObservations(model, [true, missing, false])
paths = Dict(1 => Event[], 2 => [Event(2, :S => :I, 0.75)])
problem = InferenceProblem(records; fixed_paths=paths)
question = InfectedBy(2, 1)
plan = recommend(MersenneTwister(15), problem, question; chains=2,
                 pilot=(refine=1, warmup=4, sweeps=8, batches=2))
plan
```

Here the dates and rates are fixed. A **sampled link** can alternate
between the two possible sources. An **averaged link** always gives A
a share of two thirds. The latter has zero Monte Carlo error in this
particular example. Compare the two estimates on the retained draws.

```@example diagnostic_plots
fit = infer(MersenneTwister(88), problem, plan; warmup=16, sweeps=96, save_every=2)
answer = posterior(fit, question)
@assert only(posterior_estimates(fit).estimate) ≈ summary(answer).estimate
summary(answer)
```

## Compare a running estimate with a known probability

The two chains each save every second sweep. After 16 warmup sweeps the
first saved draw is at sweep 18, the next at sweep 20. A sampled link
contributes 1 if A infected B and 0 if the source was outside. The
running mean in each chain is the fraction of sampled links from A
up to that sweep. The dotted line gives the exact probability.

```@example diagnostic_plots
averaged = posterior(fit, InfectedBy(2, 1; estimator=:conditional))
assignments = posterior(fit, InfectedBy(2, 1; estimator=:draw))
@assert all(isapprox(2/3), averaged.draws.value)
@assert assignments.draws.sweep == repeat(18:2:112, 2)
figure = Figure(size=(760, 455))
panel = precisionplot!(figure[1, 1], assignments; running=true, legend=false,
                       title="How often was A the source of B's infection?")
hlines!(panel.axis, [summary(averaged).estimate]; color=:black,
        linestyle=:dot, label="Exact probability")
Legend(figure[2, 1], panel.axis; orientation=:horizontal, framevisible=false)
figure
```

The original `answer` keeps the estimator the pilot chose. Here we can
compare both estimates on all 96 saved draws.

```@example diagnostic_plots
(; draws=length(assignments.draws.value),
   links_from_A=sum(assignments.draws.value),
   sampled=summary(assignments).estimate,
   averaged=summary(averaged).estimate)
```

Running means start over for each chain. The reported error and
effective sample size use the original draws. Averaging can hide long stretches with the same source,
so inspect the raw trace too.

In a recurrent outbreak an episode can be missing in some histories.
An undefined source breaks the trace and contributes nothing to the
running mean. Use `traceplot(answer; occurrence=true)` to see when the
source was defined. Use `traceplot(fit, ParameterValue(:rate))` for an
estimated parameter named `rate`.

## Check which part of the model changed

The recorded tests have the same likelihood for either source. The
source contribution changes when the assigned source changes. The lower
panel counts changes between saved draws, so it can miss a switch and a
switch back in the intervening sweeps.

```@example diagnostic_plots
figure = Figure(size=(840, 570))
traceplot!(figure[1, 1], fit; component=:source)
diagnosticplot!(figure[2, 1], fit; kind=:parents)
figure
```

Use `target_draws(fit)` to inspect the log posterior and its contributions.
Choose `:epidemic`, `:source`, `:observation`, `:genetic`, `:prior` or
`:posterior` with `component`. The source change counts are in
`transmission_diagnostics(fit).chains`. For a count of proposals that
actually changed the sampled state, use `move_diagnostics(fit)` and
`diagnosticplot(fit; kind=:moves)`.

For a tempered analysis, `traceplot` reads only cold chains.
`diagnosticplot(run; kind=:exchanges)` shows exchanges between neighbouring
powers of the genetic likelihood. The counts include sweeps with no saved
draw. Check `tempering_diagnostics(run)` for exchange counts and completed
round trips. A high acceptance fraction for one pair says little about
movement across the entire ladder.

## Recognize a poorly mixing production run

Consider a simpler SI model with the same entry states and B's date.
There are no recoveries or test records in this example. Allow A's
transmission rate to vary. We deliberately use a very broad prior with
a mean of 100 per day and a short run. Rates that large make it unlikely
that B remained susceptible until day 0.75. Can these chains agree on
which rates fit the date?

```@example diagnostic_plots
rates = SourceRates(0.5, RateFormula(:contact) * [0.0 1.0; 0.0 0.0])
uncertain = TNILM(people, SI(rates); initial=[:I,:S], window=(0.,1.))
study = InferenceProblem(uncertain; fixed_paths=paths, parameters=(contact=1.,),
                         priors=(contact=Exponential(100.),))
rate = ParameterValue(:contact; units="per day")
trial = recommend(MersenneTwister(91), study, rate; chains=3,
                  pilot=(refine=1, warmup=4, sweeps=8, batches=2))
display(trial)
short = infer(MersenneTwister(92), study, trial; warmup=5, sweeps=64)
estimate = posterior(short, rate)
figure = Figure(size=(760, 440))
panel = precisionplot!(figure[1, 1], estimate; legend=false)
Legend(figure[2, 1], panel.axis; orientation=:horizontal, framevisible=false)
figure
```

Compare the ranges visited by each chain. A chain can change its rate
every sweep and still explore only a narrow region. Compare each
chain's lowest and highest rates with the number of distinct values.

```@example diagnostic_plots
combine(groupby(estimate.draws, :chain), :value => minimum, :value => maximum,
        :value => (x -> length(unique(x))) => :distinct)
```

`summary(estimate).lower` and `.upper` describe the spread of the sampled
rates. The Monte Carlo standard error (MCSE) concerns the estimated mean.
Pathogen estimates simulation error from batches of consecutive draws
and checks disagreement across chains. Batches must be long enough to
capture dependence. See [Flegal and Jones](https://arxiv.org/abs/0811.1729).
The split R-hat here compares means on the original scale. Chains with
different spreads or heavy tails can fool this check, as discussed by
[Vehtari and colleagues](https://arxiv.org/abs/1903.08008). Revisit the
prior, allow more warmup and compare longer independent runs before
reporting a rate.

## Which particles support this estimate?

See the [dated specimens notebook](../examples/phylo/phylo.ipynb) for a
weighted analysis. Particle order has no sweep interpretation. For a particle fit,
`precisionplot(answer)` shows the `conditional_weight` column in
`answer.draws`. For example, suppose three particles have weights
0.2, 0.4 and 0.4. Only the first and third contain the episode. They
contribute one third and two thirds of the conditional result. If both
descend from ancestor 1, only **one lineage** informs this estimate.
For more than 32 particles, follow the cumulative weight of the largest
contributors. The second curve groups weights by initial ancestor before
sorting. If a few ancestors account for most of the weight, the lineage
curve approaches 100% sooner than the particle curve. Repeat the analysis
independently to assess simulation error.

## Repeat the tests

One of the two attended visits produced a positive test. The third visit
in the schedule was attended by B. A missed the middle visit. Both
attended visits found a person in the infectious state. With independent
test errors and sensitivity 0.8, the probability of exactly one positive
is `2 × 0.8 × 0.2 = 0.32`. The dashed line marks the observed count.

```@example diagnostic_plots
replicates = posterior_predictive(MersenneTwister(5), answer;
                                  n=500, outbreak=:same)
predictiveplot(records, replicates)
```

With `outbreak=:same` only the measurements are repeated. With
`outbreak=:new` the model also generates a new outbreak, keeping the
entry states and follow-up window. Draw the two checks separately.
`predictiveplot` always uses the replicates you pass in.

To see the counts, run
`[count(isequal(true), r.observations.data) for r in replicates]`.
For delayed reports the default statistic is the number received.
Supply `statistic` and `label` to compare another quantity on the same
scale in the observed records and every simulated data set.
