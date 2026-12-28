# Observations and sources

Read [how surveillance works](surveillance.md) before combining visits, reports or windows. Each kind of observation conveys different information. See [genetics](genetics.md) for rules about dated samples.

## From histories to observations

Declare the measurement or reporting law with `observations=law` on an
`EpidemicModel`. Bind observations with
`problem = InferenceProblem(model; data=records)`. After simulation,
`observe(rng, sim)` uses the model's law and returns `HistoryObservations`
for `InferenceProblem(records)`. The records carry the model and law.
Supply fitting parameters and priors separately. To specify the observation
law at binding, use `InferenceProblem(model, law, data)`.

Call `loglikelihood(problem, state)` to evaluate
the proposed outbreak, including the contribution from these records.
Pass an empty collection of `Report` values for observed silence in a
reporting window. Within a visit record, use `false` for a negative
test and `missing` for a missed visit.

To generate replicate measurements from a fitted history and its
parameters, use `observe(rng, fit, draw)`. If the only information comes from
`CaseReports`, supply a measurement law explicitly. Date bounds alone
do not define how a future test or report will be generated.

```@docs
Pathogen.HistoryObservations
Pathogen.observe
Pathogen.VisitSchedule
Pathogen.DelayedReports
Pathogen.Report
Pathogen.IndependentObservations
Pathogen.CallbackObservation
Pathogen.observation_loglikelihood
Pathogen.EventWindow
```

## Sources of infection

`source_probabilities` and `sample_sources` require a decomposition of
the acquisition hazards. An assignment identifies the recipient and
source episodes, with `nothing` for an outside source. A parent estimate
is conditional on the recipient episode occurring. For a whole route
or cluster, keep the links from the same history together.

```@docs
Pathogen.EpisodeID
Pathogen.Transmission
Pathogen.source_probabilities
Pathogen.sample_sources
```

## Sequences and trees

For a graph fit, specify the substitution model with `GeneticData`
and supply dated sequence records as `MCMC(model; samples=records, ...)`.
The records are available as `fit.evidence.samples` and
`genealogy(fit, draw)` uses them. Models constructed with samples in
`GeneticData` also work. Supply the sample records once.

```@docs
Pathogen.SequenceSample
Pathogen.GeneticData
Pathogen.genealogy
```

## Which parts of the history are known?

Bind complete paths to the problem before planning. In an SIS study,
`fixed_paths=Dict(2 => [Event(20, 2, :S => :I, 1.5)], 3 => Event[])`
says that person 2 acquired infection on day 1.5 and never recovered
during follow-up. Person 3 stayed in their entry state. The number 20
identifies the acquisition within this history, so a transmission link
can refer to it. Other people's paths remain uncertain. Use
`fixed_paths=history` when everyone's path is known.

For partial information, specify the actual restriction. For example,
`EventOccurrence(1, :S => :I, false)` rules out a new acquisition
without asserting anything about recovery. Use `problem.constraints.windows`
to inspect individual bounds and `problem.constraints.forbidden` to see
prohibited events. To carry **all** the restrictions into another problem,
pass `constraints=problem.constraints` or `constraints=collect(problem.constraints)`.
Supply any fixed paths separately.

A register might show that two people acquired infection on days 1 and 2
but leave their names off the date column. Bind that uncertainty directly.

```@example unordered
using Pathogen, DataFrames
people = Population(DataFrame(name=["A", "B", "C"]))
model = ILM(people, SI(0.4); initial=[:S, :S, :I], window=(0.0, 3.0))
dates = UnorderedCaseDates([1, 2], [1.0, 2.0])
problem = InferenceProblem(model; constraints=dates, fixed_paths=Dict(3 => Event[]))
path(a, b) = EpidemicState(History(model, [Event(1, :S=>:I, a), Event(2, :S=>:I, b)]))
@assert isfinite(logtarget(problem, path(1, 2)))
@assert isfinite(logtarget(problem, path(2, 1)))
@assert logtarget(problem, path(1.5, 2)) == -Inf
```

The two assignments can have different probabilities when people have
different exposures. The records rule out intermediate dates even if a
sampler proposes one.

```@docs
Pathogen.CaseReports
Pathogen.UnorderedCaseDates
Pathogen.DurationConstraint
Pathogen.EventOccurrence
Pathogen.AllCauses
```

## Network views and prior weights

```@docs
Pathogen.AbstractTransmissionNetwork
Pathogen.TransmissionNetwork
Pathogen.TransmissionNetworkPrior
Pathogen.link_frequencies
Pathogen.EndogenousTransmission
Pathogen.ExogenousTransmission
Pathogen.innerjoin
Pathogen.leftantijoin
```
