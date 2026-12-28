# Did the sampler move, and does the model reproduce the records?

Person A was infectious at entry. Person B became infected at time 0.75.
Given those histories, A contributes a rate of 1 and outside sources
contribute 0.5. The chance that A infected B is **two thirds**. A saved
outbreak can have either source, even though the probability stays the
same across draws.

This deliberately short run illustrates how to read the figures. Eight
sweeps per chain cannot establish that an analysis has converged.

```@example diagnostic_plots
using Pathogen, DataFrames, Random, CairoMakie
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
                 pilot=(refine=0, warmup=0, sweeps=4, batches=2))
fit = infer(MersenneTwister(88), problem, plan; warmup=2, sweeps=8, save_every=2)
answer = posterior(fit, question)
summary(answer).estimate
```

## Compare a probability with an assigned source

The first panel integrates over both possible sources. The second shows
the source assigned to B in each saved outbreak. A value of 1 means A
infected B and 0 means an outside source did. The first saved draw after
warmup is at sweep 4, and the next is at sweep 6.

```@example diagnostic_plots
assignments = posterior(fit, InfectedBy(2, 1; estimator=:draw))
figure = Figure(size=(760, 550))
traceplot!(figure[1, 1], answer; axis=(title="Probability that A infected B",))
traceplot!(figure[2, 1], assignments; axis=(title="Did A infect B in this draw?",))
figure
```

Read the numbers in `answer.draws` and `assignments.draws`. If a recipient
has no such episode in a draw, its source is undefined. The line breaks
at that sweep. Use `traceplot(answer; occurrence=true)` to see when the
question was defined. Use `traceplot(fit, ParameterValue(:rate))` for an
estimated parameter named `rate`. Particles have weights and ancestry
instead of a sweep order. Use `precisionplot(answer)` for particle results.

## Check which part of the model changed

The recorded tests have the same likelihood for either source. The
source contribution changes when the assigned source changes. The lower
panel counts changes between saved draws, so it can miss a switch and a
switch back in the intervening sweeps.

```@example diagnostic_plots
figure = Figure(size=(760, 570))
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

## Check what the pilot could learn

A star marks a selected candidate. Each point uses the same number of
completed comparison sweeps. The vertical coordinate is the largest
scaled Monte Carlo error among the requested questions. Here a zero
error is possible because the entire conditional probability is known
for these fixed histories and rates. A sampled indicator that happens
to stay constant during a short pilot gives inconclusive evidence.

```@example diagnostic_plots
pilotplot(plan)
```

Inspect `plan.assessment.sampler.comparisons` for the question, estimator,
elapsed time and estimated error behind each point. Times depend on the
machine and its workload. The pilot records excluded strategies with
their reasons. If it runs out of time before a fair comparison, the
figure gives the retained schedule without ranking the candidates.

## Repeat the tests

One of the two attended visits produced a positive test. The third visit
in the schedule was attended by B. A missed the middle visit. Both
attended visits found a person in the infectious state. With independent
test errors and sensitivity 0.8, the probability of exactly one positive
is `2 × 0.8 × 0.2 = 0.32`. The dashed line marks the observed count.

```@example diagnostic_plots
replicates = posterior_predictive(MersenneTwister(5), fit, answer;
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
