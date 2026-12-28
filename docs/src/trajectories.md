# How to reconstruct a person’s path

A **trajectory** is the sequence of states a person passes through, with the times of each change. A supported history is one the model and observations allow.

Use `GuidedStart()` when exact dates, tests, reports, or samples make it hard to simulate a supported starting history. Use `ConditionalPath()` to update a person's full trajectory during inference. A single update can insert, remove, retime, or change the transition labels of events, including several infections of the same person.

## Start from observations

Twenty initially susceptible people follow independent SIS processes in this example. The endpoint tests are perfect and eight specified people test positive. A forward simulation has about one chance in 720,000 of reproducing that exact set of results on any one attempt. We know from the [single-person check](start.md)
that each person has probability 3/8 of being infectious. The probability of
matching this specific pattern is ``(3/8)^8 (5/8)^{12}``. Even 1,000 attempts
have only about a 0.14% chance of success.

```@example guided
using Pathogen, StableRNGs, DataFrames
import Pathogen: DiseaseGraph

rng = StableRNG(52)
graph = DiseaseGraph(:SIS)
population = Population(DataFrame(id=1:20))
T = log(4.0)
model = EpidemicModel(ILM, graph, population, fill(:S, 20), (0.0, T),
                      (acquire=0.5, recover=0.5))
visits = VisitSchedule([(i, T) for i in 1:20])
results = [i <= 8 for i in 1:20]
fit = MCMC(model, visits, results)
start!(rng, fit, 4; initializer=GuidedStart())
[length(mc.current.history) for mc in fit.markov_chains]
```

The numbers are jumps in four starting histories. The same final tests can be consistent with different numbers of intermediate recoveries. Validate the starts, then run the sampler.

```@example guided
iterate!(fit, 200; moves=(ConditionalPath(),))
rows = history_draws(fit, 1; burnin=51)
@assert all(rows.infectious)
first(rows, 3)
```

`MCMC` treats every person as hidden by default. Pass `hidden` to select which paths can change. With guided initialization, the supplied `history` provides the other people's fixed paths. For individuals with partially known paths, leave them in `hidden` and pass `constraints` to `MCMC`. For example, `EventWindow(3, :acquire, 1.25)` pins person 3's first acquisition at time 1.25. `EventWindow(3, :recover, 1.5, 2.5; occurrence=2)` requires their second recovery in the stated interval.

### How a start is built

Guided starts draw paths using the graph, local exposure, visit probabilities, and event windows. An imperfect negative test can have positive likelihood during infection. When a required path has no incoming hazard, the initializer can revise upstream hidden paths, including paths that require further sources. It uses the specified rates throughout, so zero external hazard still requires an eligible infectious source.

It uses report dates to guide onset times and weights provisional paths by local report likelihoods, including silence during coverage. Reporting callbacks can depend on unfinished paths. The initializer checks those on the complete roster. A rate callback that reads the whole population can require another person's path first, so the search tries different construction orders. For initialization, extra opportunities for rare jumps are weighted by the interval length so refining the time partition does not inflate expected path lengths. The complete start is scored with the fitted model, including retained sources and any genetic evidence.

Each chain uses an independent random stream. A guided start draws parameters from their priors with the default `disperse=true`. Forward simulation and supplied histories use the values from `MCMC` by default. Supply `parameters` to `start!` to override them, or use `GuidedStart(disperse=false)` to use the starting values from `MCMC`. By default one conditional refinement pass over the hidden roster takes place before saving the starting row. Choose a posterior burn-in appropriate to the fitted chains.

### When the search fails

If initialization fails, the error distinguishes a provable conflict from exhausting the search and identifies the observed person or event where possible. `attempts` sets the overall search limit and `GuidedStart(backtracks=...)` sets the limit for upstream revisions per attempt. The default `initializer=:auto` selects guided search when there is an exact event date for a hidden person and no starting history. Otherwise it uses `:simulation`, which simulates forward or validates a supplied complete starting history.

## Conditional trajectory updates

A sweep with one `ConditionalPath()` attempts one uniformly selected hidden person. Use `ConditionalPath(i)` for a fixed hidden index, or assign several path updates per sweep when the hidden roster is large. These updates can fit alongside time, source, and parameter moves. `ResamplePath()` is the forward simulation proposal with a Metropolis correction and provides a simpler comparison.

Each conditional update holds the other paths fixed. Between their jumps and declared rate changes, the selected person's exit rates and the effects of each of their possible states on others are constant. If a never-infected bystander would have faced a higher hazard while the selected person was infectious, the update gives that span less weight. At a fixed acquisition, the update weights each possible preceding state by the rate of that acquisition. Rate changes take effect at the stated time. A visit sees the state after a jump at the same date.

With declared local hazards and sparse support, only jumps of potential donors and recipients need to split the focal path. Another donor outside that group can still compete at a recipient’s acquisition. The sampler updates that donor’s state before computing the jump rate. General callbacks use every other jump.

### An exact update with a random set of dates

The sampler keeps every change on the current path, then adds extra
opportunities for a transition. A **virtual jump** is an opportunity at
which the state ultimately stays the same. The set of times changes
from one update to another. Only actual changes remain in the saved
path. The following small example lists every possibility.

```@raw html
<div class="pg-lab" data-activity="bridge"></div>
```

### How the calculation scales to more opportunities

The trajectory sampler adds virtual jumps to the current path. Within a constant-rate interval, let `q[s]` be the selected person's exit rate from state `s`, and choose `Ω` above all positive exit rates in the interval. The conditional virtual jumps form a Poisson process of rate `Ω - q[s]` while the person is in `s`. At an opportunity on this random time grid, each possible transition carries its marked rate divided by `Ω`. Staying in the same state has weight `1 - q[s]/Ω`.

In addition to weights at fixed jumps and visits, each stay of length `Δ` carries the survival weight `exp(-h_others[s] * Δ)` from the other people. A **forward filter** accumulates the relative weight of reaching each
state at the next opportunity. After drawing the final state we sample
the preceding states in reverse order, using these weights and the
transitions to the already chosen future. This avoids listing all paths. The draw distinguishes parallel transition labels and can use a grid opportunity for a real jump or leave it virtual. Exact event constraints use prescribed jump times, and ordinal windows count occurrences of the specified marks.

### When does the proposed path need a correction?

An **auxiliary variable** helps us sample and is discarded afterwards.
An exact **Gibbs** step draws a variable from its distribution given
the other variables. Here alternating between extra dates and states
preserves the distribution of paths.

This is an auxiliary-variable Gibbs update for fixed follow-up with scheduled test evidence and an unrestricted jump count, including a TNILM whose source weights allow a valid assignment at every supported acquisition. Successive trajectory draws can be dependent. Extra factors, such as report or callback likelihoods, finite jump bounds, source support restrictions, and sequence likelihoods, enter a Metropolis correction. The proposal kernel is reversible for the epidemic, visit, and hard constraints it uses, so those factors cancel from the ratio. Modeling a non-legacy sequence sample requires an active episode at the sample date, included as an additional hard state constraint.

A PhyloILM proposes new episode links using epidemic source probabilities and corrects for the genetic likelihood of the resulting dated tree. This permits inserting or removing unsampled intermediaries while keeping the associated sequence observations.

### Could an unobserved contact explain two matching sequences?

When the contact is a plausible parent of two recipients, changing the contact's dates may require changing both transmissions at once. In a small PhyloILM, ask the path update to consider every possible pair of parents as it weighs that change.

```julia
pair = ResampleSources((2, 3); max_assignments=64)
schedule = Schedule(ConditionalPath(1; source_block=pair), ResampleSources())
```

The recipients here are people 2 and 3. Person 1 is the unobserved contact. The final move also gives other recipients a chance to change parents. Use `ResamplePath(source_block=pair)` for the forward proposal. The [worked example](@ref "Was A infectious early enough?") checks the effect on the chance that 1 was infectious early enough.

For each history, let ``B`` denote the selected links, ``z`` one assignment of those links, ``p(z)`` the product of their normalized epidemic probabilities and ``L(z)`` the sequence likelihood with the remaining links given. At sequence power ``β``, the correction uses the factor

```math
\sum_{z\, :\, L(z)>0} p(z)L(z)^β.
```

The other links are proposed from their epidemic probabilities. Their corresponding target terms cancel. The update draws the selected links in proportion to the summands at the resulting history, even after rejection. This restores a complete transmission network for the next move. At power zero an impossible tree still has zero weight.

If a requested episode is absent or the number of assignments exceeds the limit, the update uses an empty block for that history. It proposes all parents and uses the sequence likelihood of that proposal. The rule depends on dates and risks, so the two sides can use different blocks. A small limit can lead to frequent rejection when only a few assignments explain the sequences. A sampled shortlist is valid for a [separate parent update](genetics.md) and has a different probability correction.

### Limits that matter for interpretation

Conditional paths require fixed follow-up, rates that stay constant
between declared changes and events, and distinct event times. Under
the first-jump convention the recorded events stay fixed and you can
move their dates.

Two limits have different consequences.

- **Work per update.** `ConditionalPath(max_grid=100000)` limits the
  number of dates the calculation can process in one update. Suppose
  follow-up lasts ten days, a contact rate changes on day 3 and a
  person has visits on days 3 and 7. The fixed boundaries alone need
  three places, for days 3, 7 and 10. The two reasons for including
  day 3 count once. The person's current path, other relevant events
  and random candidate times can require many more. [The planner](choosing.md)
  checks the fixed dates. If they already exceed the limit it can
  recommend forward replacement where that is valid. If an update
  exceeds the limit during sampling, the run stops. Allow more space
  and check that the rates and times use consistent units.
- **Which histories are allowed.** `MCMC(...; nmax=k)` restricts each
  hidden person to at most `k` events. This changes the model being
  fitted. It can exclude repeat infections that occur between visits.

A path update can become ineffective when several people must change
together, particularly without external pressure. [Check mixing](diagnostics.md)
for infection occurrence, event counts, dates and links as well as
parameters. See [event-time and transmission moves](operators.md) for
updates that can help in these situations and
[Rao and Teh (2013)](https://www.jmlr.org/papers/v14/rao13a.html) for
the auxiliary-variable construction.
