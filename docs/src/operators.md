# Dates, links and parameter updates

A **move** takes a history, links and parameter values to the next
state of the sampler. A **schedule** combines moves. To understand why
a particular update might help, [walk through the animations](sampling.md).
This page gives its requirements and corrections.

```@contents
Pages = ["operators.md"]
Depth = 2
```

Use [questions and pilot comparisons](estimation.md) to choose a schedule
from the model and the estimates you need, or build one directly.

A sweep runs the moves in the `moves` tuple in order. Each move must preserve
the fitted distribution. A single `ConditionalPath()` or `ResamplePath()`
attempts one randomly selected hidden person's trajectory. Repeat path moves
within a sweep or use `ConditionalPath(i)` to update a specified hidden person.
With a plan, set `path_attempts` in `sampling_plan` and pass the whole plan
to `iterate!(fit, n, plan)`. The tuple `plan.moves` lists the kinds of moves.
The plan also records how often to try a path before continuing to the
other moves. With six hidden people, `Schedule(ConditionalPath(); path_attempts=6)`
visits each one exactly once. Specifying six separate `ConditionalPath()`
moves chooses independently each time. Check the counts with
`move_diagnostics(fit)`.
Keep a move that can add and remove events when infection status or recurrence
is uncertain. A time move can update dates and durations between path moves.

## Match the move to the evidence

| Move | What it changes | When to use it |
| --- | --- | --- |
| `ConditionalPath()` | One person's trajectory, including event count and labels | Fixed follow-up. Uses visits, event windows, incoming risk and the effects of the proposed path on other people. It can move the free dates on a path with exact pins. |
| `ResamplePath()` | One person's trajectory | Fixed follow-up with no exact dates on the selected path. Simulates with the other paths held fixed and applies a Metropolis–Hastings correction for the full target and proposal densities. |
| `EventTimeGibbs()` | One event time, with labels and any retained links fixed | Untied histories under either follow-up convention. Uses the epidemic, scheduled visit and retained source terms to propose the date. |
| [`CaseTimeSweep`](@ref) | All free dates, one decision per date | For complete case reports, sum over possible parents or preserve a sampled network during the pass. |
| [`RateAllocation`](@ref) | Linear rates and declared coefficient inputs | For an eligible additive rate model, draw the linear rates conditionally and update inputs such as a distance exponent. |
| `ShiftEventTime(width)` | One existing event time | Proposes a Gaussian displacement with standard deviation `width`, preserves within-person order and retained links, and corrects for the full target. Works with first-event conditioning. |
| `SwapPaths()` | The paths assigned to two people | Exchanges paths of hidden people with the same initial state. Can change who acquired first while preserving the unordered dates. Observations and covariates stay with their original people. |
| `ClockShift(slope=0.1)` | Acquisition dates and a positive clock rate | Use with sequences when dates and clock move together. [Estimate a slope during warmup](transmission-pilots.md). |
| `JointIntroductions()` | Two sources together | Try a common local source versus two external sources. Use with other parent updates. |
| `ChangeSharedSource((i,j))` | One shared local parent for two cases | Test a single possible parent when many people were infectious at both times. The two cases must already share a local parent. Keep moves that can split them. |
| `ResampleSources()` | Parents in a joint fit | Redraws all parents for a TNILM. With sequences it draws one child's parent conditional on the other parents and the induced genealogy. Supply a person and episode to update that parent alone. Use [a few alternatives](transmission-pilots.md) at a time with `proposals=4` when many people were infectious. |
| `ResampleSources((i,j))` | A named group of parents | [Draw them together](genetics.md) when two cases could share different local sources. Keep ordinary moves in case the group is absent or exceeds `max_assignments`. |

With only scheduled visits or no observation law,
`EventTimeGibbs()` is a Gibbs step for an ILM or TNILM. It can use a TNILM
with restricted source support because it conditions on the retained links
and scores their probabilities. Other observation laws, including delayed
reports and callbacks, and sequence evidence need a Metropolis–Hastings
correction for those terms. Scheduled visits supplied through
`IndependentObservations` still enter the time proposal.

`ConditionalPath()` is an auxiliary-variable Gibbs step with an unrestricted
jump count, no network prior or sequences, and scheduled visits or no
observation law. A finite jump bound rejects paths outside the fitted support.
A `TransmissionNetworkPrior` can remove all eligible parents for an acquisition, so the
trajectory proposal checks support before completing the draw. Reports and
callbacks enter the Metropolis–Hastings correction. A PhyloILM also proposes
links from the epidemic source probabilities and corrects for the resulting
sequence likelihood. See the [trajectory guide](trajectories.md) for how the
continuous-time proposal uses waiting times, jumps and observations.

When scoring event times, visits use the state after a jump at their date and
acquisitions use the source's state just before the jump. A declared rate
change takes effect at its date. `EventTimeGibbs()` divides the feasible time
range at fixed events, rate changes and visits. Within each resulting interval
the log density used for the proposal is linear in the moving time. The move
draws an interval by its integrated mass, then draws a truncated exponential
within it. It respects event windows and within-person order and leaves exact
pins in place. With first-jump conditioning the move normalizes the
first jump in each order and omits survival outside the extreme dates.

## Choose a schedule for a fixed case set

For one-pass SIR case reports, use
`iterate!(rng, fit, n, SIRTimeGibbs(link_rate=1.0, reversals=100))`
where the [assumptions](migration.md) hold. In a graph fit, the same
schedule can be an element of `moves`. It recognizes the single
acquisition and removal by their endpoints, independent of their names
or declaration order. Use `WithSources(SIRTimeGibbs())` for such an
ILM with individual source rates. The optimized schedule has no
correction for sequence evidence, a network prior or a reporting density.

With complete [`CaseReports`](@ref), local time-independent hazards and
hard bounds on dates and no network prior or sequences,
[compare two full passes](@ref "A complete roster with uncertain dates").
`CaseTimeSweep()` visits the free dates in a random order. Given the other
dates, the feasible interval for one date is the same in both directions.
The uniform proposal densities cancel. The acceptance ratio includes the
change in waiting times and in the total hazard at every affected jump.

With `CaseTimeSweep(condition_on_network=true)`, each parent must remain
infectious when its child acquires infection. These extra restrictions
also give the same interval in both directions. For a feasible proposal
the individual source rates at jumps stay constant, leaving just the
change in integrated hazards. An ILM uses temporary links. A TNILM
redraws its links at the end of either pass.

Use general moves for other evidence. For example, when sequences inform
the links,
`extra_moves=(EventTimeGibbs(), LinkedShift(0.5), ReverseTransmission())`
adds the general moves after the regular `iterate!` sweep. They respect
the original first-jump conditioning and hard date bounds. Use distinct
dates and keep exact tied jumps with the original batch proposals.
Inspect order and both source directions as well as individual dates.
A stable average date can conceal chains that never change order.

## Coordinate dates and transmission links

The **Metropolis–Hastings** rule uses the probability density of the
new state relative to the old one, multiplied by the probability of
proposing the reverse change relative to proposing the forward change.
The acceptance probability is this product capped at one. A change of
coordinates that alters volume also needs a **Jacobian**, the local
volume factor. Simple translations and swaps have factor one.
If a proposal interval is shorter going back, a uniform reverse density
is higher. Ignoring the interval lengths would then distort the fit.

- `PairTimeMove(:translate)` moves the beginnings of two episodes together,
  including any latent periods through first infectiousness. In
  `PairTimeMove(:gap; width=0.5)` the two dates move in opposite directions
  by up to half a time unit each. They can switch order. By default the pair
  is selected from hidden acquisitions. With `linked=true`, select a
  transmission and keep the two episodes linked in their new order. The
  acceptance ratio uses both displacement intervals. A TNILM redraws
  other parents and corrects for the probability of the selected link.
  In a PhyloILM, changing unrelated parents could break many genetic
  matches. When the dates cross, G → A → B becomes G → B → A. All
  outside links stay fixed, including any children of A. Choosing the
  new link B → A undoes the change with the same selection probability.
  The full source and genetic scores enter the ratio. A child infected
  before its proposed parent became infectious makes the proposal fail.
  Keep a separate source update to allow the pair to unlink.
- `LinkedShift(width)` selects an acquisition and translates its episode path
  and its parent's by the same displacement. Both episodes must have
  acquisitions during follow-up and belong to hidden people. Each episode path
  runs from its acquisition up to the next acquisition of that person and
  includes any intervening jumps. The draw is uniform over the interval allowed
  by the process window, event windows, within-person order and the width. The
  default width is `Inf`. The correction uses the forward and reverse interval
  lengths, and rescoring checks links to episodes outside the shifted pair.
  When several cases occur in quick succession, try
  `LinkedShift(width; descendants=true)`. It translates the parent and all
  its descendants together. It preserves every link, so a parent with three
  children is three times as likely to be selected as one with a single
  child in either direction. All selected paths must be editable.
- `ReverseTransmission()` selects a linked pair of hidden episodes acquired
  during follow-up, swaps their acquisition dates and keeps within-episode
  offsets. The former child takes the former parent's incoming link and any
  children of that parent with acquisition dates strictly between the two
  original dates. The former parent then becomes its child. The inverse swaps
  the dates back with the same selection probability and unit absolute
  Jacobian. A reversal can fail if a new parent would still be latent when
  a child acquires.
- `SubtreeMove()` selects an acquisition and proposes an eligible new parent
  outside its transmission subtree. This can include external pressure or an
  entry episode. `SubtreeMove(width=0.25)` first translates the whole subtree's
  paths, which must belong to hidden people, then proposes a parent at the
  new dates. The correction uses the forward and reverse parent counts and the
  shift interval lengths when dates move. An edit with zero reverse support is
  rejected.

When a particular comparison matters, you can add
`ReverseTransmission(pair=(22,83))` or
`PairTimeMove(:translate; linked=true, pair=(22,83))`.
Select the people before fitting. Each attempt chooses one acquisition
per person uniformly. Both counts stay the same in the reverse move,
even for recurrent disease. A missing episode or a required link that
is absent leaves the state unchanged. Choosing repeatedly until a link
is found would change the proposal probability. Keep other moves for
the rest of the outbreak and for creating or removing links.
A reversal must recover the original dates when applied twice. A proposal
that loses a short interval through rounding is rejected.

For paired dates, linked shifts and timed subtree moves, both starting points
and both displacements must lie strictly inside their proposal intervals.
A shift that rounds onto a boundary is rejected. If a supplied date is exactly on
a window boundary, use an individual time move to draw an interior date
before translating the group. Exact pins stay fixed.

A computer stores a date as the nearest floating-point number. Two
dates a few hours apart can have different precision. A group shift
draws an independent uniform offset inside each date's rounding interval,
translates the resulting points and checks the inverse with the
destination offsets. Under the continuous approximation, the probability
mass of a stored date is its density times the interval width. The
uniform offset contributes the reciprocal width. These factors cancel
and translation preserves volume. A failed round trip or a collapsed
gap leads to rejection. For very large calendar dates, work in time
since a nearby origin. An individual move can also help if a rounding
interval is too small to represent, as at time zero.

These moves use the full Metropolis–Hastings target in a TNILM or
PhyloILM. A genetic edit keeps sample collection dates and derives their
episode associations and the sequence likelihood from the proposed paths and
links. A subtree of transmission episodes can span several branches of the
genealogy. See [dated sequences and recurrent infections](genetics.md).

For a conventional ILM with decomposed acquisition rates,
`WithSources(LinkedShift(0.25))` draws temporary links, applies the joint move
and integrates out the links again. A reversal or timed subtree move can also
change the marginal history this way. A parent-only move with temporary links
has no effect on the marginal history. An ILM with only total acquisition
rates can use the direct path and time moves.

## Run a recurrent TNILM without sequences

```@example jointfit
using Pathogen, StableRNGs, DataFrames
using Distributions: Gamma

rng = StableRNG(25)
pop = Population(DataFrame(id=1:3))
initial = [:S, :S, :I]
window = (0.0, 5.0)
spark(p, pop, i, states, period) = p.spark
recover(p, pop, i, states, period) = p.recovery
risk = SourceRates(LocalRate(spark), fill(0.6, 3, 3))
model = TNILM(pop, SIS(risk, LocalRate(recover)); initial, window)
h = History(model, [
    Event(1, 1, :S => :I, 0.5), Event(2, 2, :S => :I, 1.25),
    Event(3, 1, :I => :S, 1.75), Event(4, 1, :S => :I, 2.25),
    Event(5, 2, :I => :S, 3.5),
])
visits = VisitSchedule([(1, 1.0), (1, 2.0), (2, 2.5)];
                       sensitivity=0.9, specificity=0.95)
p = (spark=0.2, recovery=0.5)
priors = (spark=Gamma(2, 0.1), recovery=Gamma(2, 0.25))
fit = MCMC(model, visits, [true, false, true]; parameters=p, priors=priors)
start!(rng, fit, 2; history=h)

moves = (ConditionalPath(), EventTimeGibbs(), LinkedShift(0.25),
         ReverseTransmission(), SubtreeMove(width=0.25), ResampleSources(),
         UpdateParameters(block=(:spark, :recovery), covariance=:prior))
iterate!(fit, 40; moves=moves, adapt_cov=5, adapt_until=20, save_every=2)
move_diagnostics(fit)
```

This short run illustrates composition and adaptation. The schedule updates
paths, dates, links and risks. For the same visits with sources integrated out,
construct the model with `ILM` and use
`(ConditionalPath(), EventTimeGibbs(), WithSources(LinkedShift(0.25)), UpdateParameters())`.

## Update parameters and continue a fit

For the complete case series above, `RateAllocation()` can follow the
date pass when each hazard is a sum of terms with at most one linear
rate per term. The rates need independent Gamma or uniform priors with
lower bound zero. Each pass assigns jumps to terms. If there is a
coefficient input to update, the proposal integrates out the linear
rates. The move draws those rates given the assignments even if it
rejected the input proposal. The next pass uses those new values. See
[`RateAllocation`](@ref) for the conditions on first-event sampling
and the Gaussian proposal scale.

`UpdateParameters()` proposes jointly from the priors. A Gaussian random
walk takes a covariance in the block's parameter units. Use a matrix or
`covariance=:prior` for an initial diagonal based on prior variances. The
prior remains in the Gaussian move's acceptance ratio. A custom
`UpdateParameters(update; block=...)` receives
`update(rng, logdensity, current)` with the parameter vector in block order.
The callback owns a complete invariant transition, and the returned point is
scored independently. If `fixed_paths` covers the roster, the default
schedule skips path proposals. A TNILM with both paths and parameters
fixed still samples sources. Use explicit parameter moves when giving a
`moves` tuple. With the default schedule, `risk_update=update` replaces
the default parameter transition.

For a graph PhyloILM, set `substitution_parameters` in `MCMC` and use
`split_parameters=true` with the default schedule to update that block and
the remaining uncertain parameters separately. A genetic parameter update
holds the links fixed and includes their probabilities and sequence evidence.
After a collapsed path or parameter update in a TNILM, the chain draws
compatible parents before another move or saved draw uses them. This applies
on both the acceptance and rejection branches of a collapsed proposal.

Each chain adapts Gaussian blocks separately up to the absolute sweep
`adapt_until`. Updates occur every `adapt_cov` sweeps and at the cutoff.
Keep the move schedule and adaptation settings when continuing. In the example,
`burnin=11` discards the starting row and the ten saved warmup rows.
`save_every=0` continues from each chain's current state and saves no
additional draws.

Use `threaded=true` for independent chains with thread-safe callbacks,
or load Pathogen and named callbacks on all workers before using
`distributed=true`. Choose one option for initialization or continuation.
Each chain keeps its own random stream across calls and workers. With
one local chain a supplied RNG to `iterate!` drives that chain. See
[computation](computation.md) for details.

`move_diagnostics(fit)` reports attempts, actual changes, infeasibility,
elapsed time and Metropolis acceptances. Reordering an unchanged list of
transmissions or relabelling event IDs does not count as a change. Gibbs
steps can draw the current value. A rejected collapsed proposal can still
change the sources. Use posterior draws to assess changes in occurrence,
event count, order and attribution. The first timing can include compilation.

## Extend a schedule

Try [changing two sources and the clock together](introductions.md).
You can check this custom step in both directions and compare all six
trees in the example with an exact calculation.

Define `apply_move(rng, move, problem, draw, workspace)` for a custom move.
Return a complete, supported `HistoryDraw` with a current score and the
required episode links. Keep the supplied problem and accepted draw
read-only. Treat the workspace as scratch for the chain, and preserve fixed
paths, exact dates and the bounds on event counts. When adapting or composing
moves, complete each transition before passing its state to the next one.
Custom callbacks report attempted and changed states. Pathogen cannot
infer their internal acceptance decisions. A custom Metropolis–Hastings move needs the target ratio, both selection and
proposal probabilities and any Jacobian.

Use `logtarget(fit, draw.state)` to check a returned or saved state from the model
inputs. The built-in moves can update affected rates and local observation
terms for an edit. General rate and observation callbacks can require a full
recalculation. A fresh evaluation gives an independent check on the saved
log posterior. See [computing rates](computation.md)
for the callback dependencies that enable incremental updates.
