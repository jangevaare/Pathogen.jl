# Event-time and transmission moves

Use `EventTimeGibbs()` to update one jump time given all other jumps, its transition label, parameters, and any retained parents. It works directly on conventional `ILM` histories, including models that specify only total acquisition hazards. Use `LinkedShift`, `ReverseTransmission`, and `SubtreeMove` with retained episode links in a `TNILM` or `PhyloILM`. For a conventional `ILM` with decomposed acquisition hazards, `WithSources` draws temporary episode links and integrates them out again after the joint move.

These moves keep the number and labels of the events in each person's path. Use [`ConditionalPath()`](trajectories.md) or `ResamplePath()` alongside them when infection status, recurrence, or the order of an individual's transitions is uncertain. Individual time moves can change durations and transmission gaps between linked shifts.

## A recurrent TNILM without sequence observations

```julia
using Pathogen, Random

rng = MersenneTwister(25)
graph = DiseaseGraph(:SIS)
pop = Population(DataFrame(id=1:3))
initial = [:S, :S, :I]
window = (0.0, 5.0)
rates = (acquire=SourceRates(0.2, fill(0.6, 3, 3)), recover=0.5)
model = EpidemicModel(TNILM, graph, pop, initial, window, rates)
h = History(graph, initial, window, [
  Event(1, 1, :acquire, 0.5),
  Event(2, 2, :acquire, 1.25),
  Event(3, 1, :recover, 1.75),
  Event(4, 1, :acquire, 2.25),
  Event(5, 2, :recover, 3.5),
])
visits = VisitSchedule([(1, 1.0), (1, 2.0), (2, 2.5)];
                       sensitivity=0.9, specificity=0.95)
results = [true, false, true]
fit = MCMC(model, visits, results)
start!(rng, fit; history=h)
iterate!(rng, fit, 40; moves=(ResamplePath(), EventTimeGibbs(), LinkedShift(0.25),
                             ReverseTransmission(), SubtreeMove(),
                             SubtreeMove(width=0.25), ResampleSources()))
```

To fit the same visits with sources marginalized, construct the model with `ILM` as its first argument and run the time update alongside `ResamplePath()` and `WithSources(LinkedShift(0.25))`. Temporary augmentation can change the marginalized history through a date edit. Reattaching a subtree at unchanged dates while using temporary links leaves the marginalized history unchanged.

## Update parameters and retain selected draws

`UpdateParameters()` proposes from the priors. A Gaussian random walk can work better when observations constrain a parameter to a small part of its prior range. Pass a block of parameter names and a covariance matrix in those units or use `covariance=:prior` to set the initial diagonal from prior variances. For example, when the model has priors named `spark` and `recovery`, run

```julia
moves = (ConditionalPath(), UpdateParameters(block=(:spark, :recovery), covariance=:prior))
iterate!(fit, 1_000; moves=moves, adapt_cov=50, adapt_until=500, save_every=5)
move_diagnostics(fit)
```

Each chain tracks a separate empirical covariance per block. Keep the schedule and adaptation settings the same when continuing a run. With these settings the covariance freezes after sweep 500 and `burnin=101` discards the initialization row and the 100 retained warmup rows. The Gaussian proposal is symmetric and the prior remains in the acceptance ratio. A custom callback receives a fresh conditional log density and the current vector in block order. It owns the entire transition. The returned point is scored independently of the last evaluation.

For a graph PhyloILM, name the parameters that drive the substitution model with `MCMC(...; substitution_parameters=(:clock,))`. A default sweep with `split_parameters=true` updates that block and then the remaining uncertain parameters. The joint default updates all uncertain parameters at once. A parameter move in a genetic fit holds the parents fixed and includes their changed probabilities. A non-genetic TNILM restores the conditional parents after the collapsed update.

`move_diagnostics` reports attempts, actual changes, infeasibility, time and Metropolis acceptances. A conditional draw can give the same value. A rejected collapsed move can still produce different sources. With `save_every=0` the chain advances without storing additional rows. Its `current` state contains the latest history and parameters. Retain paired histories and parameters for retrospective attribution. A summary of marginal dates cannot recover whole transmission networks.

## Proposals and corrections

`EventTimeGibbs()` uses fixed follow-up. It keeps the chosen jump between the preceding and following jumps of the same person and respects its `EventWindow` constraints. Within this range, fixed jumps, rate changes, and visits divide time into intervals. On each interval the log epidemic density plus retained source and visit scores takes the form `a + b*t`. The slope is the total rate after the moving jump minus the total rate before it. The intercept accounts for fixed-event hazards, source assignments, and visits on either side. An interval can have zero mass, for example when a fixed child would acquire from a parent that is still latent. The move draws an interval by its integrated mass, then draws a truncated exponential time within it. The interval endpoints have zero probability. At an exact visit date, replay uses the state after the jump. At an exact transmission date, it uses the source state before acquisition. A declared rate change takes effect at its date.

The time update is a Gibbs step with fixed follow-up when the observation terms consist of scheduled visits alone or there are no observation terms, and the model has no genetic evidence. For other observation laws or genetic evidence, the integrated epidemic, source, and visit terms cancel from the Metropolis–Hastings ratio. The other observation terms and the reconstructed genetic likelihood supply the correction. Exact dates stay pinned. For the legacy single-pass SIR observation convention, use `SIRTimeGibbs` where its documented assumptions hold, or use `ShiftEventTime` with the full target.

`LinkedShift(width)` uniformly chooses an acquisition with an explicit link. If the parent also acquired during follow-up, the parent and child episode paths are translated by the same displacement. Each episode path contains the acquisition and all jumps up to just before the next acquisition of that person. The translation interval is bounded by follow-up, event windows, the order of each person's jumps, and `[-width,width]`. The default `width=Inf` uses the full interval. Full rescoring checks the links that cross the translated set, including other children of either episode. The proposal ratio multiplies by forward interval length divided by reverse interval length.

`ReverseTransmission()` chooses a retained acquisition uniformly. For a parent `A` that acquired during follow-up and then infected `B`, it exchanges their acquisition dates while holding the other dates in each path at their original offsets from acquisition. `B` inherits the incoming link to `A` and any children of `A` that acquired strictly between the two original acquisition dates. `A` becomes a child of `B`. The other edges retain their assignments. The inverse chooses `A` and has the same probability. Exchanging the two dates has unit absolute Jacobian in acquisition and offset coordinates. Rescoring checks all affected links and leaves covariates and observation records with their original individuals.

`SubtreeMove()` chooses a subtree root uniformly from retained acquisitions and chooses a different positive-weight source outside the subtree. External pressure and eligible entry episodes can be proposed. The descendants and their mutual links stay the same. `SubtreeMove(width=...)` with positive width first translates the subtree paths by a truncated uniform displacement. It then computes candidate parents at the proposed dates. The reverse proposal computes its candidate parents at the original dates, excluding the proposed parent. The proposal ratio includes the forward count divided by the reverse count and, for the timing variant, the two interval lengths as for `LinkedShift`. Proposals with zero reverse support are rejected.

For all three joint Metropolis–Hastings moves, replay scores the epidemic, retained sources, observations, and genetic evidence over the proposed history. Samples retain their collection dates and their episode assignments are recomputed from the edited paths. A transmission subtree can contain episodes from the same individual or span several branches of the induced sequence tree.
