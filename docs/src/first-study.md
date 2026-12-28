# Two people, three visits

**A could have recovered between two negative tests.** In this example A has a
52.31% chance of acquiring infection during follow-up and a 27.96% chance of
being infectious at the last visit. Which probability you need depends on
whether you are counting infections or estimating current prevalence.

## Describe the study

Both people start susceptible. Rows in the contact matrix identify possible
sources and columns identify recipients. Each susceptible person also faces
a rate of 0.5 per day from outside the pair. Recovery returns a person to
susceptibility. A missed visit contributes no test result.

```@example study
using Pathogen, DataFrames, Random

people = Population(DataFrame(name=["A", "B"]))
last_visit = log(4.0)
known_time = 0.6762752085397787

disease = DiseaseProcess(:S, :I; infectious=[:I])
disease[:S, :I] = Acquisition(SourceRates(0.5, [0.0 1.0; 1.0 0.0]))
disease[:I, :S] = 0.5

visits = VisitSchedule([(1, last_visit/3), (1, 2 * last_visit/3), (1, last_visit)];
    sensitivity=0.8, specificity=0.9, missed=[false, true, false])

model = ILM(people, disease; initial=[:S, :S], window=(0.0, last_visit),
            observations=visits)

# A simulation and a fit use the same process and measurement law.
data_rng = MersenneTwister(51)
sim = simulate!(data_rng, Simulation(model))
synthetic = observe(data_rng, sim)

# Fit the observations from the study. Only B's complete path is fixed.
records = HistoryObservations(model, [false, missing, false])
fixed_paths = Dict(2 => [Event(2, :S => :I, known_time)])
problem = InferenceProblem(records; fixed_paths)

questions = (EverInfected(1), InfectiousAt(1, last_visit), InfectionDate(1),
             InfectedBy(2, 1), InfectedBy(1, 2))
records.data
```

B's known history is fixed, including the absence of a recovery. A's
unobserved history must explain both the test results and the timing of B's
infection. Keep the simulated observations separate from these study records.

## Estimate the answers

```@example study
plan = recommend(problem, questions...; chains=4)
fit = infer(MersenneTwister(53), problem, plan; warmup=250, sweeps=1_000)
answers = posterior_estimates(fit)
@assert isapprox(answers.estimate[1:2], [0.523070369, 0.279601324]; atol=1e-8)
select(answers, :question, :estimate, :occurrence, :mcse)
```

The two status calculations integrate over A's possible paths. The other
estimates vary between runs. Check the Monte Carlo standard error (MCSE)
before using a small difference to support a decision.

## Who could have infected whom?

```@example study
result = posterior(fit, InfectedBy(1, 2))
examples = realizations(MersenneTwister(54), fit, result; n=6)
summary(result)
```

The first index is the recipient. **If A was infected**, the probability
that B caused A's first episode is 37.55%. **Across all possible histories**,
the probability of that episode and that source together is 19.64%. The
reverse direction, A infecting B, has probability 13.55%. Both directions
can occur in a single outbreak when someone is infected twice.

These reference values come from [a separate calculation](../../test/interaction_oracle.jl).
It tracks three possibilities for A at each visit and at B's acquisition.
A can be susceptible with no earlier infection, infectious, or susceptible
again. At B's acquisition the paths with an infectious A receive more weight.
See [the posterior guide](posterior.md) for how to choose illustrative histories.

## Allow time to try several strategies

For a larger study, replace the planning line with the following call.
The deadline is shared across initialization and comparison. A schedule may
be usable even when there was too little information to rank candidates.

```julia
plan = recommend(MersenneTwister(52), problem, questions...;
    chains=4, pilot=(seconds=30, refine=4, warmup=32, sweeps=128))
display(plan)
```

Read `plan.assessment.status` before deciding what to run.

| Status | What happened |
| --- | --- |
| `:static` | The planner inspected the model and records without using any random numbers. |
| `:starts_only` | Each chain has a valid starting history. Use `pilot=(refine=4, sweeps=0)` to request this step alone. |
| `:ranked` | The pilot could compare strategies. Inspect `plan.assessment.sampler.comparisons` to see the uncertainty and cost for each question. |
| `:inconclusive` | The original strategy remains in place. Read `plan.notes` to see whether a rare episode, an unchanging answer or disagreement between chains prevented a choice. |

If the budget runs out before every chain has a starting history,
`StartExhausted` reports the attempts. Check dates and constraints before
allowing more time. A calculation already in progress can finish after
the deadline. Only complete comparison rounds count toward the ranking.
Omit `seconds` to request the same amount of work on different computers.

Pilot draws do not enter the estimate. With a plan in hand, use the same
`infer` call as above. For a shorter script, supply the records and inputs once.

```julia
fit = infer(MersenneTwister(53), records; questions, fixed_paths,
            chains=4, warmup=250, sweeps=1_000)
```

[Run this study](../examples/sis/first_study.jl) or
[check the one-person calculation by hand](start.md).
