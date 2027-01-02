# Could an unsampled person connect two cases?

C is infectious at the start. B acquires infection later and stays
infectious. A tests negative twice and misses a visit. A could still
have acquired infection from C, passed it to B and recovered before
the last visit. A could even have become infected again.

How much does a sample from C tell us if we already have a sample from B?
Here we compare a single position in their sequences. This small
[simulated SIS outbreak](../examples/phylo/phylo.ipynb) has an
independent calculation for each answer. Given A's states, test results
are independent. The missed visit gives no information about illness.
Specificity is 90%, so a susceptible person tests negative nine times
out of ten. Introductions start with independent ancestral bases, each
equally likely.

```@raw html
<div class="pg-lab" data-activity="intermediary"></div>
```

**Try 100% sensitivity.** The last negative test rules out infection
**at that visit**. Earlier transmission remains possible. At 80%
sensitivity, matching bases raise the chance of the route C → A → B
from 6.8% to 9.7%. Different bases lower it to 3.7%. These probabilities
depend on the exposures, clock and [ancestry model](genetics.md).

Count the route only if **the same episode** of A received infection
from C and passed it to B. Check within each possible history.
Multiplying two average link probabilities can combine incompatible
episodes.

## Add the sequence information in stages

A **particle** is one possible history together with its transmission
links and parameters. **Sequential Monte Carlo** (SMC) uses many particles.
Each has a weight measuring its contribution to the answer. In
**annealed SMC** we increase the influence of the sequences in steps
until they have their full weight. Each step covers the entire outbreak
in continuous time.

1. Draw histories, sources and parameters. Account for the epidemic,
   observations, source assignments and how we drew them.
2. **Resample** if a few particles carry most of the weight. This makes
   copies of some histories and drops others.
3. Give each particle its own chance to change dates, links and other
   unknowns using MCMC updates at the current sequence weight.
4. Increase the sequence weight and repeat. At full weight skip
   resampling and keep the weighted results.

Start in the [documentation environment](examples.md). The observed
history supplies B's known infection and C's fixed path. A's entire
trajectory is unknown. We use [conditional paths](trajectories.md) and
updates to transmission sources.

For the following cells, run the [sequence notebook](../examples/phylo/phylo.ipynb)
through the definitions of `example`, `intermediary` and `exact`.
These functions specify the evidence, trace the route and compute its
probability independently.

```@setup particles
using Pathogen, DataFrames, LinearAlgebra, PhyloModels
include("docs/notebooks.jl")
NotebookPages.run!(@__MODULE__, "phylo",
    cell -> !isempty(intersect(get(cell["metadata"], "tags", []), ["model", "reference"])))
```

```@example particles
using Pathogen, StableRNGs, Statistics
ex = example(:match)
plan = recommend(StableRNG(525), ex.problem, ex.questions...; chains=2,
                 pilot=(refine=1, warmup=4, sweeps=8, batches=2))
display(plan)
result = infer(StableRNG(524), ex.problem, plan; algorithm=:smc,
               history=ex.observed, options=(particles=32,), sweeps=2)
posterior_estimates(result)
```

Use `particle_estimate` for a question about several links together.
A function can also return `missing` when a question does not apply.
Then `occurrence` gives the weight of the histories where it does apply
and `estimate` averages over those histories.

```@example particles
estimate = particle_estimate(intermediary, result)
(; estimate, reference=exact(:match).intermediary)
```

For one possible transmission tree use `rand(rng, result)`. This draws
a complete state according to its weight. Repeated draws from one
result share the same pool of histories.

## Was there enough variety?

```@example particles
result.stages
```

- `power` is the fraction of the **log** sequence likelihood included so
  far. Even at zero, samples must fit their episodes and have a finite
  log sequence likelihood. A zero sequence probability is impossible.
- `particles`, `ess` and `largest_weight` describe the pool **before**
  resampling. The first count can be smaller than requested if some
  proposals failed. With weights summing to one, the effective sample size
  here is ``1/\sum_i w_i^2``. It tells us how concentrated the weights are.
- `ancestors` counts different starting particles still represented after
  resampling. Two copies can subsequently change in different ways.
  `moved` counts particles whose state changed during MCMC updates at
  that step. Check for changes in the quantities of interest.

In `particle_estimate`, `effective_particles` measures concentration over
the particles where the question applies. `effective_lineages` first
pools their weights by starting particle. Neither gives the number of
independent posterior draws.

**Repeat the whole fit.** Use independent random streams. Increase the
number of particles, vary the initial proposal and compare the answers.
The standard error below measures simulation error in the average
of these runs. It cannot detect a route missed in every run.

```julia
function one_estimate(seed, ex)
    r = infer(StableRNG(seed), ex.problem, plan; algorithm=:smc,
              history=ex.observed, options=(particles=256,), sweeps=2)
    particle_estimate(intermediary, r).estimate
end
p = [one_estimate(i, ex) for i in 524:531]
(; average=mean(p), mcse=std(p)/sqrt(length(p)), range=extrema(p))
```

Particles have no meaningful order for trace plots or a chain
diagnostic such as R̂. The weight-based effective size also differs
from the [effective size of a Markov chain](diagnostics.md).

## What if the field evidence points the other way?

Now C and D match at eight sites. Each could have acquired infection
from A or outside the study. The [exposure model](tempering.md) makes
both from A very unlikely before considering the sequences. After
accounting for those matches the exact probability is 49.8%. We assume
the sites evolve independently given the tree. Separate introductions
have independent ancestral bases.

```@raw html
<div class="pg-lab" data-activity="particles"></div>
```

**Press Play, then choose “Keep the weights” and replay.** We start with
two copies of every possible network and leave out MCMC changes so that
you can follow each copy. Early resampling can remove every copy of the
shared local parent. Eight equal weights at the end can hide that loss.

Try a deliberate change. Initially give every eligible source the same
chance, keep all the weights and add the sequences in one step. This is
**importance sampling**. We correct the weights for the way we proposed
parents. The model still says an outside source was about 208 times as
likely for each person before sequences.

```@example particles
include("docs/examples/dates-and-parents/competing_sources.jl")
rare = CompetingSources.example(:outside; chains=0)
balanced = annealed_smc(StableRNG(441), rare.fit; history=rare.history,
                        particles=32, source_mix=1, powers=(0,1),
                        resample_threshold=0, sweeps=0)
both = particle_estimate(CompetingSources.both_from_a, balanced)
(; estimated=both.estimate, reference=rare.probability)
```

This time the initial source draws are random. The exact balance of the
animation is a teaching device. More equal proposals can be wasteful
when most possible parents have little support even after sequencing.

If a sample rules out the most likely source, the remaining parents
might be so unlikely under the exposure model that no starting particle
chooses them. At extreme scales even a positive probability can round
to zero. A positive `source_mix` gives each eligible origin a chance.
For a small group you can also sum over the alternatives in log space.

## Can we include every possible parent?

Try “Sum over all four pairs” in the animation. Compare the bars with
the eight draws below them. If each of two people has two possible sources,
there are just four ways to assign the pair. We can score all four for
each history. This costs extra tree calculations but keeps a plausible
explanation in the comparison even when no particle happened to draw it.

```@example particles
group = ResampleSources((rare.c, rare.d))
summed = annealed_smc(StableRNG(443), rare.fit; history=rare.history,
                      particles=32, sweeps=0, source_block=group)
answer = particle_estimate(CompetingSources.both_from_a, summed;
                           source_block=group)
@assert answer.estimate ≈ rare.probability
(; estimated=answer.estimate, reference=rare.probability, summed=summed.stages.summed)
```

The two uses of `source_block` have different jobs.

- In `annealed_smc` each particle gets credit for **all** the supported
  assignments in the group at the current dates and parameters. At the
  new power, draw one assignment for each copy before running other updates.
  Inspect `stages.summed` for the number of particles that used the sum.
- In `particle_estimate` the **answer** averages over these assignments
  within each retained particle. This also works on a previous run.
  It cannot replace missing dates or clock rates. A question can return
  `missing` on some assignments. Then `occurrence` is the total probability
  of assignments where it applies. `log_occurrence` keeps even very small
  probabilities on the log scale.

Here the dates and risks are fixed and the group covers every uncertain
source. Even one particle gives the exact answer **when we average over
the assignments**. With uncertain histories, a given source can be
infectious in some histories and ineligible in others. Repeat the fit.

For a recurrent infection, `ResampleSources((i,j); episodes=(2,1))`
selects person `i`'s second acquisition during follow-up and `j`'s first.
Use `ResampleSources(:all)` to try the whole network. By default the
limit for a group is 64 assignments. Two recipients with ten possible
parents each would already exceed it. If a selected episode is absent,
there is only one possible assignment, or the group exceeds
`max_assignments`, the calculation uses the particle's current parents.
No low-probability parent gets cut from the model.

For ordinary MCMC you can also [redraw the group together](genetics.md).
Use that move alongside updates that cover everyone else.
A [limited parent comparison](transmission-pilots.md) such as
`ResampleSources(i; proposals=4)` can also run as an MCMC move
between stages. For `source_block` a single recipient needs an exact sum.
For two recipients you can also compare a short list of pairs.

### Was A infectious early enough?

Keep the recipients' dates and samples from the last example. Now
we have no observations of A. All three start susceptible. A can
acquire from outside at rate 0.2 per day and stays infectious thereafter.
C acquires on day 1.5 and D on day 2.5.

```@example particles
contact = CompetingSources.contact()
r = annealed_smc(StableRNG(441), contact.fit, contact.plan;
                 history=contact.history, particles=32, sweeps=2,
                 source_block=ResampleSources((2,3)))
chance = particle_estimate(CompetingSources.both_from_a, r;
                           source_block=ResampleSources((2,3)))
early = particle_estimate(CompetingSources.early, r)
reference = CompetingSources.contact_exact()
(; before_C=early.estimate, both=chance.estimate, reference)
```

With the two dates alone the chance that A acquired before C is 25.9%.
The matches raise that chance to 41.0%. The chance that A infected
**both** cases is 20.4%. If a run has too few histories where A became
infectious before C, averaging over the parents at the end can still
underestimate the shared source. This is why the example sums over
parents during the fit as well.

You can also integrate both parents inside a [trajectory update](trajectories.md).
Each step proposes a path for A, averages over possible origins of C and D
when weighing that path, and draws compatible links before saving a
complete history. The same step works in a Markov chain or between
particle stages. This small run illustrates the interface. Use longer
independent runs to judge precision.

```@example particles
group = ResampleSources((2,3))
updates = Schedule(ConditionalPath(1; source_block=group), ResampleSources())
questions = (EverInfected(1; time=1.5),
             CustomQuestion("A infected both", CompetingSources.both_from_a;
                            outcome=:binary, always_defined=true))
plan = recommend(contact.fit, questions...; schedule=updates)
chains = infer(StableRNG(442), contact.fit, plan; history=contact.history,
               chains=2, warmup=8, sweeps=32)
posterior_estimates(chains)
```

!!! tip "Check the answer without sampling"
    Suppose A acquires at time ``t``. Until then, each recipient has
    only the outside rate of 1. Afterwards A adds rate ``s≈0.00481``.
    For recipient dates ``u`` and ``v``, the extra survival factor
    is ``\exp[-s\{\max(u-t,0)+\max(v-t,0)\}]``.

    Before ``u`` the four assignments have relative weights ``1,s,s,s^2 F``,
    with ``F≈43{,}221`` the sequence likelihood ratio for a shared source.
    Between ``u`` and ``v`` only D could have acquired from A. The weights
    are ``1,s``. Later only the two outside sources remain possible.
    Integrate each sum with the survival factor and A's acquisition
    density ``0.2\exp(-0.2t)``, including the probability of no acquisition
    through day four. The [script](../examples/dates-and-parents/competing_sources.jl)
    evaluates these integrals.

### What if each case has 16 possible sources?

Partition each recipient's background rate of one equally between
outside exposure and 14 additional infectious people. C and D have
different sets of contacts. Only A could have infected both. All the
additional contacts were infectious at entry and have independent
ancestral sequences. This leaves our exact answers unchanged.

Suppose first that A became infectious before C. Each recipient has
16 possible sources. Trying every combination means scoring 256
assignments. The grid below shows all 256. Each mark is one pair of
sources. The row gives C's source and the column gives D's. O and Out
mean an outside introduction.

```@raw html
<div class="pg-lab" data-activity="pairPool"></div>
```

**Press Play.** We chose a particular list of five slots to illustrate
one update. It starts with different parents and proposes four more
pairs. Two slots suggest A infected both cases. Repeated proposals
count separately. Try skipping the correction. Giving a rare source
more chances to appear should not change its probability in the model.

**Try a list without the shared parent.** Even a perfect match cannot
select a pair that never entered the list. In the fit, each new comparison
uses fresh proposals. Repeat runs with more proposals if the answer
depends on a few unusual histories.

Now let A's history vary again. With an uncertain acquisition date,
the reference is 20.4%. The 49.8% in the illustration conditions on A
being infectious early enough.

```@example particles
many = CompetingSources.contact(contacts=14)
short_list = ResampleSources((2,3); proposals=4)
weighted = annealed_smc(StableRNG(733), many.fit, many.plan;
    history=many.history, particles=32, source_block=short_list)
answer = particle_estimate(CompetingSources.both_from_a, weighted)
(; estimated=answer.estimate, reference=reference.both,
   full_tables=weighted.stages.summed, sampled_tables=weighted.stages.pooled)
```

The sampler uses all assignments if five slots suffice. Otherwise,
it makes a short list per particle. At the start all five slots are
new. Each starting particle draws its pair before any copying, so
copies can begin with identical parents. At later stages one slot
keeps the current pair. After weighting and any copying at those
stages, each copy draws a pair independently before other updates.
`source_mix` still applies to parents outside the comparison.

Use this approach for two specific recipients when a joint explanation
could easily be missed. It still costs time to identify the eligible
sources. If many parents could infect **both** people, proposing one
of them uniformly can miss the one with strong support.

For a check on a small fit, give `particle_estimate` an **exact**
group such as `ResampleSources((2,3); max_assignments=256)`. This sums
over all possible pairs at the retained dates and rates. The short
lists used earlier are discarded after each update.

## Should I try particles?

| What you know about the outbreak | Practical check |
|:--|:--|
| Several small clusters have plausible alternative sources. Dates or short windows are known. | Try particles alongside [tempered chains](tempering.md). Compare introductions and important links in independent runs. |
| A few rare household links could explain striking matches. | Try summing over a few parents or [changing two sources together](transmission-pilots.md). A smaller increase in sequence weight cannot recover a missing explanation by itself. |
| Many people were infectious at once and contacts differ greatly by distance or setting. | Uniform choices across sources can waste most particles. Check the first effective size and the final number of lineages. |
| A long epidemic, recurrent episodes or many tightly dated samples leave few plausible paths. | Check how many proposals have positive weight. Supply known paths and date windows. Consider a tailored proposal or [guided starts](trajectories.md) for MCMC. |
| Little sequence variation and clear transmission windows already identify likely sources. | Try ordinary MCMC. Weigh the cost of maintaining many histories against precision on dates and sources. |

Work increases with particles, stages and sweeps. Each particle stores a
complete state. Start small on a single process. If no proposal has
support, check the data and constraints before increasing the count.

## How the weights are calculated

Use a graph or one-pass PhyloILM. No `start!` is needed. A previous fit
can supply fixed paths or a fixed roster of events. The sampler draws
fresh parameters, uncertain dates and sources.

Parameters ``θ`` come from their priors, so those densities cancel. For a
history ``H`` drawn from ``q_H`` and assignments ``Z`` from ``q_Z``, the
initial log weight is

``\ell_{\rm epidemic}+\ell_{\rm observation}+\ell_{\rm source}
-\log q_H(H\mid θ)-\log q_Z(Z\mid H, θ).``

- In a fixed window, the default draws required dates uniformly inside
  their [event windows](trajectories.md). A pinned date has probability
  one. The proposal simulates remaining free transitions, excluding an
  exit while its next occurrence is reserved. Its density includes
  waiting time. With an entirely free roster simulated from the epidemic
  model, the epidemic and path proposal terms cancel.
- With first-jump conditioning, the graph proposal retains the event
  marks. A one-pass fit draws dates from reports and finite nonnegative
  delay bounds. These uniform proposal densities leave the original
  [hard bounds](surveillance.md) in the fitted model.
- For a graph, `proposal(rng, problem, parameters, reference)` can supply
  `(history=h, logdensity=logq)` or `nothing` on failure. Include the
  normalized probability density of the returned path over all ways to
  generate it. The proposal must be able to reach every supported path.
  Failed proposals have zero weight and still count in the denominator
  when estimating the initial normalizing constant. If large survival
  terms cancel, compute `logq` in higher precision before returning it.
  The built-in proposal and replay widen their calculations together
  for large waiting-time costs.
- For each acquisition, let ``p_j`` be the normalized source probability
  given the history and parameters before considering sequences. With
  `source_mix` equal to ``ρ`` and ``m`` supported origins, the proposal
  probability is ``(1-ρ)p_j+ρ/m``. Unsupported origins remain impossible.

For an increase ``δ`` in power and log sequence likelihood ``L_i``,
multiply each weight by ``r_i=\exp(δ L_i)`` and normalize. By default
the sampler tries to increase the power while keeping the **relative
conditional effective size** ``(\sum_i w_i r_i)^2 / \sum_i w_i r_i^2`` at least
`conditional_ess`. This measures the effect of the new step alone. You
can also supply fixed increasing `powers` from zero to one. With groups
of sources this criterion need not change monotonically. The search
keeps a step that passes the check. A larger step might also pass.

Resampling uses one random offset on a grid of evenly spaced points
along cumulative weight. It occurs below `resample_threshold * particles`
except at the final step. At every power each particle then takes
`sweeps` passes through the same fixed [sampling plan](estimation.md).
These updates preserve the distribution at that power, so the weights
stay with the updated particles. Keep the same requirements for custom
moves as in [tempering](tempering.md).

### Summing over a small group

Fix the dates, parameters and all other parents. Call their collective
value ``x``. For the selected assignments ``z`` write ``p(z\mid x)``
for the product of their conditional source probabilities before
sequence data, and ``L(x,z)`` for the **log** sequence likelihood of
the entire forest. The group's contribution at power ``β`` is

```math
M_β(x) = \sum_{z:\, L(x,z)>-\infty} p(z\mid x)\,\exp\{β\,L(x,z)\}.
```

At power zero replace the selected parents' contribution to the initial
importance weight with ``M_0(x)``. This keeps only compatible trees,
even if the first parent draw was incompatible. When increasing the
power from ``β`` to ``β'``, multiply the particle weight by
``M_{β'}(x)/M_β(x)``. Draw the new parents in proportion to the terms
of ``M_{β'}(x)``. This restores a complete tree with the right conditional
distribution. The formula applies separately to each particle. Outside
the group the source proposal and its correction are unchanged.

### Why can we sample just a few pairs?

Let the proposal for a pair be ``q(z\mid x)``. Half the time we draw
one of the common local episodes uniformly for both recipients. Half
the time we propose the two sources independently, using the
[one-parent mixture](transmission-pilots.md#How-the-probabilities-stay-correct)
for each. If there is no common episode we always propose independently.
Use the **sum** of the probabilities of the routes that can produce
the pair. Two outside introductions are separate origins.

With ``K`` slots and pairs ``z_1,\ldots,z_K``, replace the exact sum by

```math
\widehat M_β(x) = \frac{1}{K} \sum_{i=1}^K w_i(β), \qquad
w_i(β) = \frac{p(z_i\mid x)}{q(z_i\mid x)} \exp\{β L(x,z_i)\}.
```

An incompatible assignment has weight zero at every power. At
initialization all slots come independently from ``q``. All ``K`` count
in the divisor, even when none has support. In that case the particle
has zero weight. The original two parents were proposed independently
given the dates and parameters. We discard them and their corrections.

To see why **later** comparisons must retain the current pair, imagine
putting it in a uniformly selected slot ``J`` and drawing the others
from ``q``. The joint density for the list and the selected index,
apart from the other factors in the target, is

```math
\frac{1}{K} p(z_J\mid x) \exp\{β L(x,z_J)\}
    \prod_{i\ne J} q(z_i\mid x).
```

Integrating out the other slots recovers the original distribution.
Given the list, choose ``J`` in proportion to ``w_J(β)``. At a fixed
power this gives a [Gibbs update](transmission-pilots.md). Only the
relative weights matter, so the current pair can occupy the first slot.

Summing over ``J`` gives the product of all proposal probabilities
times ``\widehat M_β(x)``. On increasing the power use the ratio
``\widehat M_{β'}(x)/\widehat M_β(x)`` on the **same list**. Restore a
selected slot independently for each copy at the new power. Drawing
two fresh lists for the ratio would lose this argument. These identities
compare fixed powers. A schedule chosen from the particles introduces
the usual caveats about adaptation.

!!! warning "Comparing models"
    `log_normalizer` accumulates the log of the estimated integral for the
    chosen score. Date units, omitted observation constants, conditioning
    and adaptive powers matter. Taking a logarithm also introduces bias.
    Do not use differences as evidence for one model over another without
    checking compatible normalized models and numerical stability.

## Check the small example independently

Follow A in three states until B acquires at time ``u``. A has never
been infected, is infectious, or is susceptible again after recovery. The
[notebook](../examples/phylo/phylo.ipynb) propagates these probabilities
with a matrix exponential. Before ``u`` the weights include the chance
that B stayed susceptible. At ``u`` multiply by the rate for each possible
origin of B. After ``u`` B contributes to A's risk. Multiply by the
probability of a negative at each attended visit.

For a shared lineage splitting at time ``t`` with both samples at ``T``,
the relative single-site [JC69 likelihood](genetics.md) is
``1+k\exp[-2λ(T-t)]`` against independent origins. Here ``k`` is 3 for a
match, −1 for different bases and 0 with only B sampled. The clock is
``λ=0.25``. A direct C → B split occurs at ``u``. For C → A → B the
split occurred earlier, when C infected A.

A fourth weight follows current infections of A from C and discounts
them at rate ``2λ`` until ``u``. This integrates over those earlier dates,
including repeat infections. Multiply that weight by
``k\exp[-2λ(T-u)]`` for the additional sequence contribution. Sum over
A's state at the end and divide each route's weight by the total to get
the probabilities in the first figure.
