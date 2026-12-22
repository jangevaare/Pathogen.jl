# Fitting and updates

Use [the worked example](estimation.md) to build a schedule and [the guide to updates](choosing.md) to check its assumptions. Each move has to leave the same fitted distribution unchanged.

## Starting and continuing a fit

```@docs
Pathogen.MCMC
Pathogen.MarkovChain
Pathogen.GuidedStart
Pathogen.start!
Pathogen.iterate!
```

## Choosing a schedule

```@docs
Pathogen.InferenceQuestion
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
Pathogen.RateScale
```

## Implementing a move

```@docs
Pathogen.apply_move
Pathogen.GeneticTarget
Pathogen.logtarget
```
