# Fitting and updates

Use [the worked example](estimation.md) to build a schedule and [the guide to updates](choosing.md) to check its assumptions. Each move has to leave the same fitted distribution unchanged.

## Plan and run an analysis

Bind the records in `problem = InferenceProblem(records)`. Use
`plan = recommend(planning_rng, problem, questions...; chains=4, pilot=(warmup=64, sweeps=128, batches=8))`, inspect
`plan.schedule` and `plan.assessment`, and run
`fit = infer(production_rng, problem, plan)`. Either call also accepts
`HistoryObservations` or a configured `MCMC`. To plan and fit in one
call, use `infer(rng, problem; questions, pilot=(warmup=64, sweeps=128, batches=8))`.
When you supply a plan, it already holds the evidence, priors and
questions. Make a new plan if any of them change before fitting.

Recommendations use model declarations and recorded evidence. Private
pilots are optional. Run independent production chains and check the
precision of the questions you intend to report. A result from
`infer` keeps the plan so `posterior_estimates(fit)` uses its questions.

```@docs
Pathogen.StartExhausted
Pathogen.SamplingPlan
Pathogen.InferenceProblem
Pathogen.recommend
Pathogen.infer
Pathogen.model_capabilities
Pathogen.outbreak_profile
```

## Starting and continuing a fit

Use `start!(rng, fit, state)` to import a supported starting state.
Use `iterate!` on the existing chain or fit to continue its tuning
and sweep count. A plan supplied to `iterate!` must match the fit.
For an ordinary fit from `infer`, use `iterate!(fit, n, fit.plan)`.
Calling `infer` again on a started fit uses its current states to
start fresh chains with new streams and tuning.

```@docs
Pathogen.MCMC
Pathogen.MarkovChain
Pathogen.GuidedStart
Pathogen.start!
Pathogen.iterate!
```

## Choosing a schedule

A `Schedule` applies complete moves in order. Include a move that can
change episode counts when occurrence is uncertain. For a schedule you
supply, `sampling_plan(fit, schedule, questions...)` attaches questions
and selects estimators. For a one-pass schedule, use `risk_covariance`
or `substitution_covariance` to set initial proposal matrices. Pass
`adapt_cov=0` when running to keep those matrices fixed. With a schedule
or plan, `iterate!` defaults to no further adaptation. To adapt during
warmup, set `adapt_until` to the last warmup sweep. To run a
particular one-pass chain, call `iterate!(rng, chain, fit, n, schedule)`.
`TemperedMCMC` and `annealed_smc` check that the moves support their
intermediate sequence targets.

```@docs
Pathogen.Schedule
Pathogen.sampling_plan
Pathogen.tune_sampler
Pathogen.tune_transmission
```

## Exchanging histories between replicas

```@docs
Pathogen.TemperedMCMC
Pathogen.tune_tempering
Pathogen.tempering_diagnostics
Pathogen.supports_tempering
```

## Weighting histories in stages

```@docs
Pathogen.ParticleFit
Pathogen.annealed_smc
Pathogen.particle_estimate
```

## Allowing the number of events to change

```@docs
Pathogen.ConditionalPath
Pathogen.ResamplePath
```

## Changing dates and sources

```@docs
Pathogen.EventTimeGibbs
Pathogen.ShiftEventTime
Pathogen.CaseTimeSweep
Pathogen.SwapPaths
Pathogen.LinkedShift
Pathogen.ReverseTransmission
Pathogen.SubtreeMove
Pathogen.PairTimeMove
Pathogen.JointIntroductions
Pathogen.ChangeSharedSource
Pathogen.ClockShift
Pathogen.ResampleSources
Pathogen.WithSources
Pathogen.SIRTimeGibbs
```

## Sampling parameters

```@docs
Pathogen.UpdateParameters
Pathogen.RateGibbs
Pathogen.RateAllocation
Pathogen.RateScale
```

## Implementing a move

```@docs
Pathogen.apply_move
Pathogen.GeneticTarget
Pathogen.logtarget
```
