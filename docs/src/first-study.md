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

```julia
pilot = (refine=4, warmup=64, sweeps=128, batches=8)
plan = recommend(MersenneTwister(52), problem, questions...; chains=4, pilot)
display(plan)
plan.assessment.sampler.timing
```

Check which updates were compared and read the stated reason if the pilot
kept the original schedule. Each candidate started with the same set of
possible histories. Only complete rounds count towards the comparison.

```julia
fit = infer(MersenneTwister(53), problem, plan; warmup=250, sweeps=1_000)
answers = posterior_estimates(fit)
for (row, exact) in zip(eachrow(answers), (0.523070369, 0.279601324))
    if row.estimator === :conditional
        @assert isapprox(row.estimate, exact; atol=1e-8)
    end
end
select(answers, :question, :estimate, :occurrence, :mcse)
```

For a status question, the conditional calculation integrates over A's possible paths. A calculation that counts sampled states varies between runs. Check the Monte Carlo standard error (MCSE)
before using a small difference to support a decision.

## Who could have infected whom?

```julia
result = posterior(fit, InfectedBy(1, 2))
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
See [the posterior guide](posterior.md) for how to count histories with
a missing episode and [the plotting guide](plotting.md) for how to read
the distribution of infectious counts over time.

## Allow time to try several strategies

For a larger study, replace the planning line with the following call.
The deadline is shared across initialization and comparison. A schedule may
be usable even when there was too little information to rank candidates.

```julia
plan = recommend(MersenneTwister(52), problem, questions...;
    chains=4, pilot=(seconds=30, refine=4, warmup=64, sweeps=128, batches=8))
display(plan)
```

Read `plan.assessment.status` before deciding what to run.

| Status | What happened |
| --- | --- |
| `:static` | The planner inspected the model and records without using any random numbers. |
| `:starts_only` | Each chain has a valid starting history. Use `pilot=(refine=4, sweeps=0)` to request this step alone. |
| `:assessed` | One schedule could be assessed. There was no comparison between schedules. |
| `:ranked` | The pilot could compare strategies. Inspect `plan.assessment.sampler.comparisons` to see the uncertainty and cost for each question. |
| `:inconclusive` | The planner keeps the original schedule if eligible and included, or the first compatible one. Read `plan.notes` to see whether a rare episode, an unchanging answer or disagreement between chains prevented a choice. |

If the budget runs out before every chain has a starting history,
`StartExhausted` reports the attempts. Check dates and constraints before
allowing more time. A calculation already in progress can finish after
the deadline. Only complete comparison rounds count toward the ranking.
Omit `seconds` to request the same amount of work on different computers.

## Repeat the decision

A timing comparison can change even when the random seeds stay fixed.
Save the chosen plan with the prepared states, measured work, planning
seed and production settings. Restore it in the same trusted environment,
with the same definitions for any callbacks. Use the bound problem in
the saved plan to preserve the identity of the analysis.

```julia
using Serialization, Pkg
decision = (; plan, planning_seed=52, production_seed=53, warmup=250, sweeps=1_000,
             julia_version=VERSION, packages=Pkg.dependencies(), threads=Threads.nthreads())
serialize("study-decision.jls", decision)
saved = deserialize("study-decision.jls")
repeat_fit = infer(MersenneTwister(saved.production_seed), saved.plan.problem, saved.plan;
                   warmup=saved.warmup, sweeps=saved.sweeps)
```

Pilot and warmup states stay out of the estimates. To resume the actual
production streams, save the fitted chains as well. Never deserialize an
untrusted file.

[Run the SIS notebook](../examples/sis/sis.ipynb) or
[check the one-person calculation by hand](start.md).
