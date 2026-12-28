# Watch a sampler at work

Begin with one possible reconstruction of a study, then change it in
a way that preserves the **posterior**, the distribution of histories
and parameters given the data. When we do this repeatedly we obtain a
**Markov chain**. Its next state depends on the current one. A good
choice of moves lets us visit quite different plausible explanations.

Open the [standalone presentation](../presentation.html) for all the lessons.
The figures start paused. Step through a change, replay it, or read the
numbers in the tables. Keyboard users can tab to each button and press
Space or Enter. Escape pauses the animation.

## Change who was ill and when

Four people share 12 days of follow-up. A acquired infection, infected B,
recovered and acquired again from B. B also infected C. D has two negative
tests. Each acquisition leads directly to infectiousness and recovery
returns a person to susceptibility. Some updates use the recorded
parents in this starting history, others average over possible sources.

```@raw html
<div class="pg-lab" data-activity="moves"></div>
```

### Five things to try

| Select | Look for | A question to ask |
|:--|:--|:--|
| Condition a whole path | D can be infectious between visits | Is a test sensitive enough to rule out infection on its date? |
| Change the signed gap | B and C can exchange order while other dates stay put | Which links must change if a gap crosses zero? |
| Reverse a transmission | The earlier child becomes the parent | Can each remaining recipient still have acquired from its assigned source? |
| Move a subtree with sample evidence | An attachment and dates change together | Did the induced genealogy change the genetic score? |
| Try an impossible link | The source becomes ineligible | Which part of the log score goes to minus infinity? |

The build draws these examples using `apply_move` and checks each
result against `logtarget`. We select outcomes that show the intended
change, restarting from the same history. The impossible link is a
deliberate edit to illustrate rejection. These examples do not measure
long-run acceptance. Do not compare the absolute log scores of
different model families.

A **Gibbs update** draws one quantity conditional on everything held
fixed. A **Metropolis–Hastings update** compares the model scores before
and after a proposal. It also accounts for the chance of proposing that
change in each direction. It can accept a smaller log score. If a path
proposal is rejected, the path stays as it was. An update that averaged
over possible parents can still redraw them after the decision.
See the [assumptions for each move](operators.md).

### Visit one date or the whole roster

Suppose all infections are known, but the visits only tell us when each
one could have happened. `ShiftEventTime(width)` picks a movable date and
proposes a zero-centred Gaussian change with standard deviation `width`.
An exact elapsed time links two events into one group. Moving that group
translates both dates and leaves the interval unchanged. Check the whole
history after each attempt, including the parents and all visit results.

A date has the same chance of selection in both directions. Its window
can be nearly closed by the current locations of neighbouring events.
Dropping such a date from the pool on this sweep would change the reverse
selection probability. Instead, an unsupported proposal leaves the dates
in place. A move cannot split a tie with a different group or introduce
a new tie. The Gaussian displacement has the same density in either
direction, and translating one free date has a Jacobian of one. Thus
only the change in the log target enters the acceptance decision.

With `scan=:batch` or `scan=:pass`, each attempt starts from the latest
accepted history. The probability of choosing a particular ordered list
of ``k`` groups from ``n`` is ``(n-k)!/n!``. The reversed list has the
same probability. Each of the individual updates preserves the posterior,
so their composition and a random mixture of these orders preserve it too.
See [Tierney (1994)](https://doi.org/10.1214/aos/1176325750) on combining
Markov transitions. Compare [coverage and cost](@ref "How many dates change together?")
before deciding how many groups to visit per sweep.

The [greenhouse](../examples/tomato/tomato.ipynb) and
[Hagelloch](../examples/hagelloch/hagelloch.ipynb) studies have a
complete list of cases. Their sampler can draw a proposed date uniformly
within its current bounds. Follow the [two acceptance calculations](@ref "Choose a schedule for a fixed case set")
and compare the fraction of dates changed with the effective sample size
of a particular date. Proposing every date does not guarantee movement.

### Follow one reversal through the code

Select **Reverse a transmission** above, then compare the score
contributions. The proposed history changes A → B → C into A → C → B.
B and C exchange their acquisition dates, days 2 and 3.25. Their
recoveries move with them, so each keeps the same infectious duration.
B can still infect A on day 6.25. Reversing the arrow alone would
require C to infect B before C acquired infection.

The epidemic log likelihood falls by 0.30. The observations, source
probabilities and priors have the same scores in this example. There
are no sequences. The forward and reverse selection probabilities
match and the swap preserves volume. The chance of accepting **this**
proposal is therefore `exp(-0.30)`, about 74%. This differs from the
fraction of proposals accepted over a run.

| Step | What happens in Pathogen | Where to look under `src/` |
|:--|:--|:--|
| Choose a move | `recommend` checks the model, evidence and questions. A schedule bundles the updates for one sweep. | `planning/recommendations.jl`, `history/planning.jl` |
| Propose dates and sources | `apply_move` for `ReverseTransmission` constructs a candidate history and repairs affected links together. It checks that the inverse can recover the original dates. | `history/network_moves.jl` |
| Score the candidate | The joint edit checks the fixed paths and constraints, computes changed likelihood terms and checks each proposed source. A PhyloILM can require a different genealogy. | `likelihood/changes.jl`, `history/genetics.jl` |
| Accept or reject | The move supplies the proposal correction separately from the model score. A rejected reversal returns the previous draw. | `history/moves.jl`, `likelihood/score.jl` |
| Save and summarize | `EpidemicState` holds the history, links and parameters. The chain records selected sweeps. `question_draws` reads each retained state so related questions refer to the same reconstruction. | `histories/state.jl`, `inference/MarkovChain.jl`, `analysis/answers.jl` |

Two details matter when extending this code. First, keep scratch data
in a `LikelihoodWorkspace` private to each evaluation. The [rate
guide](computation.md) explains when an edit can reuse a calculation.
Check a saved score independently with `logtarget(fit, draw.state)`.
Second, decide which links are being averaged out. With `WithSources`
a marginal ILM can draw temporary links, move dates and links together,
then discard the links. Genetic evidence can couple several links.
`logtarget(fit, state; integrate_sources=[child])` sums over one child's
eligible parents while retaining the other assignments. The joint
calculation is in `likelihood/parent_sum.jl`.

For the history of these ideas, compare [date exchanges](sampler-history.md#Travel-together-or-exchange-places)
with [subtree moves](sampler-history.md#Detach-a-group-and-try-another-parent).
To implement a move, use the [extension example](extensions.md). The
file names above describe this version's implementation and can change.

## Change a rate

Now suppose we have three recoveries in ten infectious person-days.
We want the recovery rate ``r``. With each infectious period following
an exponential law, the likelihood for ``r`` is proportional to
``r^3 \exp(-10r)``. A Gamma prior with shape 2 and scale 0.5 contributes
``r \exp(-2r)``. Multiplication gives the conditional distribution
`Gamma(5, 1/12)` in Julia's shape and scale convention.

```@raw html
<div class="pg-lab" data-activity="rates"></div>
```

A **random walk** proposes a value near the present one. Change the
width and follow the acceptance decision. **Slice sampling** introduces
a random height under the density and then looks for values above it.
Here the interval is easy to compute. The [optional Julia adapter](examples.md)
uses a general slice algorithm. It may evaluate the density many times.
A **direct draw** uses the known conditional distribution.

### When is a direct draw available?

- `RateGibbs(:recovery)` uses an independent Gamma prior and linear
  contributions. For the recovery example above the conditional mean
  is ``5/12`` per day. The [rate model](computation.md) needs to express
  the multiplier using `RateFormula`.
- `RateGibbs(:outside, :beta)` can update two competing rates together,
  even when the origin of each acquisition is uncertain. Conditional
  on a history, the contribution of each mixed jump has the form
  ``a \cdot \mathrm{outside} + b \cdot \beta`` with nonnegative coefficients.
  This calculation accounts for the competing explanations.
- `RateScale(:outside, :beta, :recovery)` changes a common scale when
  the affected terms scale by known powers and the exposures are linear.
  This leaves ratios unchanged. Include an update that changes them.
- Use `UpdateParameters` when a shortcut's conditions fail. The rate
  steps require fixed observation parameters and no unaccounted
  dependence. Network weights, first-jump normalization, the clock
  model and which parents stay fixed can all affect eligibility.
  For direct updates in a genetic analysis, hold parents fixed with
  `condition_on_network=true` and use a fixed substitution model.

!!! note "A mathematically simple model can still need a general update"
    With fixed parents, equal prior weights cancel at each acquisition.
    If the weights differ, Pathogen keeps the normalization terms even
    when you can simplify their ratio by hand. A direct update can
    then be unavailable. Use `UpdateParameters` for the block.

    Rate draws and the intermediate shares of two competing rates
    must fit in positive `Float64` numbers. A Gamma prior with shape
    0.001 can put substantial probability closer to zero than the
    computer can represent. The planner screens for this. An explicit
    direct update can stop with an arithmetic error. Check the prior
    in the units of your study. Discarding small draws or replacing
    them with a chosen minimum would change the model.

## What to watch after a run

A chain may visit many different dates while keeping exactly the same
order. It can also move rapidly between orders while both dates drift.
[See two schedules on the same data](diagnostics.md). To watch a path
gain or lose events, [inspect the random opportunities](trajectories.md).
To select a schedule, start with [what you know about the outbreak](choosing.md).
To see when identical samples still leave two plausible transmission
routes, [compare the branch lengths](reconstruction.md).
To watch a rare source disappear as evidence accumulates, [follow eight
weighted histories](annealing.md).
For the origins of these methods and related implementations, see the
[historical guide](sampler-history.md).
