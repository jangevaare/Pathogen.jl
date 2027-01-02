# Do the chains agree on how infection entered?

A field team is deciding whether to investigate one local cluster or
several exposures outside the study group. An **introduction** is an
acquisition attributed to an outside source during follow-up. Someone
already infected at entry can transmit without adding an introduction.

In the illustration, A is an introduction. B and C could each have
acquired infection from A or from outside. Each column is one possible
history for all three people. Read the two sources down the column.

```@raw html
<div class="pg-lab" data-activity="overlap"></div>
```

**Press Play.** Both chains keep a 50% chance of an outside source for
B and a 50% chance for C. The average count stays at two. Yet the first
chain can alternate between one and three introductions while the
second always has two. A mean transmission network would miss this.

**Overlap** compares two distributions. Take the smaller fraction at
each count, then add those fractions. Zero means that the chains have
no counts in common. One means that their histograms agree. These eight
histories per chain are constructed to show what can go wrong.

## Try a small fit

Start four chains for the [three-person example](introductions.md).
Use different sources and clock rates. The **clock** controls the
rate of sequence change. We know all three acquisition dates here.

```@example screen
using Pathogen, StableRNGs, DataFrames
include("docs/examples/dates-and-parents/origins.jl")
fit = OriginChoices.small_example()
d = first(fit.markov_chains).current
a, b, c = [t.child for t in d.sources]
rng = StableRNG(726)
for (clock, parent_b, parent_c) in ((0.08,a,a), (0.3,nothing,b), (0.18,a,nothing))
    links = [Transmission(a,nothing), Transmission(b,parent_b), Transmission(c,parent_c)]
    start!(rng, fit; history=d.history, sources=links, parameters=(; clock))
end
transmission_diagnostics(fit; burnin=0).introductions
```

The rows above describe our starting choices. A **pilot** is a short trial on separate copies
of the chains. Use its results to choose extra moves. The pilot does
not advance the original chains.

```@example screen
trial = tune_transmission(rng, fit; warmup=16, sweeps=64)
@assert all(mc -> length(mc.draws) == 1, fit.markov_chains)
trial.plan
```

The plan keeps the ordinary updates so that other sources and histories
remain reachable. The additional choices stay fixed during the fit.
Give the production chains their own warmup and exclude it along
with the initial state. These short runs demonstrate the interface.

```@example screen
iterate!(fit, 8, trial.plan; save_every=0)
iterate!(fit, 32, trial.plan)
report = transmission_diagnostics(fit)
@assert nrow(report.trace) == 4 * 32
report.chains
```

```@example screen
report.overlap
```

Use `report.introductions` for count frequencies. Plot
`report.trace.introductions` against `report.trace.sweep` separately
by chain. Check increases **and** decreases. With thinning, a pair of
consecutive saved histories can hide many changes between them.

```@example screen
report.conflicts
```

* `occurrence_gap` compares the chance that an episode happened.
  Here every person is known to have acquired once.
* `source_gap` compares **who infected whom**, conditional on the
  episode happening. It gives the largest **total variation distance**
  between two chains' source distributions. This is one minus their
  overlap. A value of 0.3 means 30% of the probability would have to
  change hands to make the distributions agree.
* `external_gap` focuses on the outside source. Check the denominators
  in `report.episodes` and individual sources in `report.parents`.
  A source comparison is missing if fewer than two chains saw the
  episode often enough.

For recurrent infection, compare the first acquisition with the first,
the second with the second and so on, within each person. Episode 0
as a source means infection at entry. Source person 0 means outside.
These are **sampled** links. To average over alternative parents in
each saved history use [source probabilities](genetics.md) instead.

## Which updates does the pilot add?

| What the chains show | What the pilot can try | When it may struggle |
| --- | --- | --- |
| A → B in one chain and B → A in another | A reversal that changes both dates and direction | Exact dates, long latent periods or children outside the pair can prevent the reversal. |
| One local source for B and C versus two introductions | Change both sources together with `JointIntroductions()` | Low outside pressure, few shared infectious contacts or an unsupported sample ancestry can preclude one direction. |
| Two cases share a parent in every chain, but the chains name different people | [Draw both parents together](genetics.md) or try one new common source with `ChangeSharedSource((i,j))` | Checking every combination can be costly at peak prevalence. The cheaper move needs an existing shared parent. |
| One case has many plausible sources | Compare a few parents at a time with `ResampleSources(i; proposals=4)` | A parent rarely proposed can take a long time to appear. Moving a link alone cannot change the order of infection. |
| Clock rates rise as acquisition dates get later, or fall as they get later | Propose a common date shift and a change of clock together | One narrow date window can limit the entire group. Try a subset of people. |

The pilot reserves the last four choices for PhyloILMs. In an ordinary TNILM,
a full source draw already samples all parents given the dates and
risks. A persistent disagreement can reflect **different infection
histories**. Check dates, order and status. A conventional ILM has
no retained links to diagnose.

The pilot uses [the existing schedule](estimation.md) unless you supply
one. For the [30-case example](reconstruction.md), keep its manual steps
and inspect what changes. All 30 cases must acquire once under its
SI graph and date constraints.

```julia
include("docs/examples/dates-and-parents/reconstruct.jl")
outbreak = DatesAndParents.build(; root=-4.0, seed=1607)
plan = sampling_plan(outbreak, DatesAndParents.moves())
trial = tune_transmission(StableRNG(8683), outbreak, plan;
                          warmup=500, sweeps=250, min_present=50)
trial.diagnostics.pairs
trial.diagnostics.directions
trial.clock
```

`pairs` compares the fraction sharing a local parent with the fraction
both acquired outside. `directions` compares the two directions of a
direct link. `shared_parents` compares two different common local
sources. For example, one chain assigns both recipients to A more
often and the other assigns both to B more often. Each comparison uses
draws containing **both** episodes.
The pilot looks for one fraction to rise and the other to fall between
the same two chains. The smaller change is the **contrast**. It looks
among up to 24 episodes per screen by default. The screens start from
differences in outside probability and in the full source distribution,
respectively. They can miss a conflict. The general two-source move
also tries pairs outside the shortlist. The pilot adds it only when
some pair in a final pilot history has both possibilities, after
checking the network prior. For instance, a closed ward with no outside
pressure has no need for a move that adds introductions.

For competing local sources the pilot keeps the strongest contrast
for each pair. It checks that both parents could have infected both
recipients in at least one final pilot history. Suppose each recipient
had four possible sources. The pilot can add a joint draw over all
16 assignments, including the ones in which the pair splits up.
That is its default limit, `max_assignments=16`.

In a crowded ward, 16 possible sources per person would mean checking
256 assignments. If every eligible history exceeds the limit, the
pilot instead tries one shared local source at a time. It keeps the
original updates. If the plan includes `ResampleSources()`, the pilot
avoids adding extra single-parent draws for the same two recipients.
Use `max_assignments=0` in `tune_transmission` to disable both joint
additions. Each update checks the current dates and sources again.
If the recipients have different parents, this cheaper step waits
until another update gives them a shared local source.

The tree can still rule out an assignment. If the strongest contrast
involves parents that were never eligible together, the pilot also
checks other pairs of eligible sources for the same recipients, at
the same threshold. It can miss sources that were eligible only at
other dates.
[Compare these moves with genetic tempering](tempering.md).

### What if many contacts were infectious at once?

A large roster need not be expensive if only a few people could
have infected each case. Check how many people were infectious
at the possible acquisition times. A slow recovery or a sharp peak
in incidence can give each case many possible parents.

Try the small calculation below. Three people were infectious. An
outside introduction was also possible. A had little contact with
the recipient. Contact rates and the network prior give A only a
10% chance of being the source. Their samples have matching bases.
The recipient acquired infection on day 1.5. A was sampled on day 3
and the recipient on day 3.5. The JC69 clock is 0.02 per day and
different introductions have independent roots.

```@raw html
<div class="pg-lab" data-activity="parentPool"></div>
```

Each bar gives the expected fraction of chains at that source after
the indicated number of updates from the same start. We can calculate
this exactly by summing over the proposed sources at each step.
A **full conditional probability** uses every eligible parent and
holds dates, parameters and the rest of the network fixed.

The pilot adds up to two single-parent updates per sweep. Each
compares the current source with **up to four alternatives**. This
limits how many different trees it needs to score. Check how often
the recorded parent changes and what the step costs with
`move_diagnostics(fit)`. Keep the broad updates too.

* To check every eligible parent, use
  `tune_transmission(rng, fit; source_proposals=0)`.
* To skip the extra single-parent steps, use `max_sources=0`.
* If the chains disagree about which case came first, inspect
  `trial.diagnostics.directions`. Try more reversals with
  `max_pairs=4`. This also raises the limit for each kind of pair
  update. Check the notes in `trial.plan` before committing to a
  long run.

A pilot can mistake noise for a pattern, especially with rare infections
or many potential parents. Its default 0.25 threshold is a practical
screen. Use more than one starting explanation. Check [precision and
agreement](diagnostics.md) on fresh draws, including dates, individual
links and the clock. If infection dates are poorly observed or most
samples have the same sequence, several explanations can remain
plausible even after the chains mix well.

## How the probabilities stay correct

**Two sources.** `JointIntroductions()` chooses uniformly from all
pairs sharing the same parent episode, counting two outside origins
as a pair too. It chooses a pair before checking feasibility. A pair
with no supported alternative leaves the chain in place. The move
changes a shared local source to two introductions. In reverse it
chooses uniformly among the local episodes eligible at both times.
The clock and dates stay fixed. This differs from the
[teaching example with a fixed anchor](introductions.md).

Suppose there are `N` pairs before, `N′` after and `m` eligible
common local parents. For the move from one local parent to two
outside sources, multiply the new-to-old joint density ratio by
`N / (N′ m)`. This is the reverse proposal probability divided by
the forward probability. Reverse the ratio to go back. For a fixed
pair and episode numbers, the pair-selection terms cancel. Parent
eligibility is checked separately at both acquisition times.

**Changing a shared local source.** `ChangeSharedSource((i,j))`
acts only if the two selected acquisitions already share a local
parent. Suppose `m` local episodes could have infected both. Choose
one of the `m` uniformly, including the current parent. Keep the
dates, parameters and other links fixed. The proposal probability
is `1/m` in both directions, so the acceptance ratio uses the full
target ratio. Both parent probabilities and the sequence likelihood
can change. With very different household or distance risks, a
uniformly chosen parent can have little support. Keep ordinary
updates to allow two different parents or outside infection.

**One parent among many.** Suppose ten contacts were infectious.
One lived in the same household. We want to try that contact often
while still giving a distant contact a chance. Keep the current parent
and propose four more, independently. Each proposal flips a fair coin.
One side uses the source probabilities given the epidemic and the
network prior. The other gives every eligible source the same chance.
Outside exposure is an option when supported. If there are at most
five choices, simply draw from the full conditional.

For the calculation, let ``p_j`` be the source probability before
sequences, ``m`` the number of options and ``q_j=(p_j+1/m)/2`` the
proposal probability. Let ``L_j`` be the likelihood of all sequences
under parent ``j``. Choose one of the five slots with weights
``p_j L_j^β / q_j``. Here ``β=1`` for an ordinary chain. Impossible
trees always have zero weight. Two copies of a parent give it two
slots. Repeated slots share one likelihood in the comparison.
If the parent changes, the sampler rebuilds the chosen tree once
to update its cache. This saves storing all candidate trees.

Why keep the current parent? Imagine hiding it in a uniformly
chosen slot and filling the others from ``q``. Given all the slots,
the probability a particular one held the original is proportional
to its target probability times the proposal probabilities of all
the others. Dividing by the product over **all** slots gives the
weights above. Redrawing the hidden slot is a Gibbs update. It
preserves the target, but successive parents can be strongly
correlated. This is **iterated sampling–importance–resampling**.
See [Cardoso and colleagues, Section 2.1](https://proceedings.neurips.cc/paper_files/paper/2022/file/04bd683d5428d91c5fbb5a7d2c27064d-Paper-Conference.pdf)
and the earlier [multiple-proposal construction](https://www.math.ntnu.no/preprint/statistics/2004/S4-2004.pdf).

**Two recipients with many sources.** Use
`ResampleSources((i,j); proposals=4)` to compare the current pair with
four new proposals. The two recipients can have different parents or
share one, including when the current parents differ. The proposal
gives extra chances to common local episodes. The pilot still uses
`ChangeSharedSource` for a large group. The [worked comparison](annealing.md)
shows how to use the same five slots in a particle fit.

**Dates and clock.** A later infection leaves less time for sequence
change before sampling. A faster clock can compensate. The pilot
regresses log clock rate on the mean movable acquisition date **within**
chains. Different starting values alone cannot create a slope. By
default it tries a joint move at absolute correlation 0.3 or higher.
The width is at most twice the within-chain standard deviation of the
mean date, with a further limit of one log unit of clock change.
A shift `d` adds the same time to selected acquisition dates and their
progression through first infectious onset. With slope `s`, it multiplies
the clock by `exp(s*d)`. The acceptance ratio includes this multiplier
for the change of scale and the forward interval length divided by
the reverse length. The full model scores the result. Keep separate
clock and date updates so that the relationship can change.

For graph fits, automatic clock selection looks for a positive rate
named `clock` with nonnegative prior support. Pass another positive
rate by name or set `clock=nothing`. A signed log rate needs a different
transformation. One-pass fits support this move with an absolute JC69
clock. With tied one-pass dates or unbounded report lags, the pilot
keeps the original schedule and reports discrepancies.

Phylogenetic samplers have long used related changes to time and
rate. See the [BEAST 2 up–down example](https://www.beast2.org/2019/08/01/increasing-ess.html)
and [Douglas and colleagues on adaptive dating](https://doi.org/10.1371/journal.pcbi.1008322).
For a different model allowing multiple introductions, see the
[extension of phybreak](https://doi.org/10.1371/journal.pcbi.1010928).
These comparisons concern the statistical problem. The operations above
act on Pathogen's infection episodes and their dated samples.
