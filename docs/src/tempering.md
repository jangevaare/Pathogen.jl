# When can tempering help with sequence evidence?

Two patients, C and D, have identical sequences at eight sites. Two people
infectious at the beginning of the study, A and B, had similar contact
with them. Either A or B could have infected both.

Consider a sampler that changes one person's source at a time. To get
from “both from A” to “both from B” it must first split the pair. With
unrelated entry infections a split makes the sequence match hard to
explain. A chain may keep choosing A even when the two explanations
have equal support.

**Tempering** runs extra chains that give less weight to the sequences.
Each runs the usual updates. Neighbours sometimes propose exchanging
all their infection histories, sources and parameters. The chain that
uses the full evidence is called **cold**. Only that chain contributes
posterior draws. Run several independent groups to check agreement.

## Try changing the evidence

```@raw html
<div class="pg-lab" data-activity="temper"></div>
```

**Press Play.** How often could a single redraw split the pair at zero
sequence weight? Now change the possible origins. In this second model,
outside infection is about 208 times as likely as infection from A
before considering the sequences. We chose the rates to give two
introductions and a shared parent equal support at full weight.

Reducing the weight on sequences leaves that difference in exposure
intact. The auxiliary chains favour outside infection. A proposal to
move those introductions into the cold chain can still be very unlikely.
Try [changing two sources together](transmission-pilots.md) as well.
You can also [compare several weighted histories](annealing.md) and watch
what happens when an important route disappears early.

## Fit the two local sources

Run this from the repository root in the [documentation environment](examples.md).
The [companion script](../examples/dates-and-parents/competing_sources.jl)
starts four chains, two at each shared source. Infection dates are known.
We can compute the answer independently for all four networks.

```@example hot
using Pathogen, StableRNGs, Statistics, DataFrames
include("docs/examples/dates-and-parents/competing_sources.jl")
ex = CompetingSources.example(:local)
probabilities = CompetingSources.check(ex)
DataFrame(C=["A","A","B","B"], D=["A","B","A","B"], probability=probabilities)
```

First try the ordinary updates. Here we show short runs to illustrate
what to measure. Counts in a single run depend on the random draws.

```@example hot
function compare_sources(fit)
    found = [CompetingSources.both_from_a.(c.draws[2:end]) for c in fit.markov_chains]
    DataFrame(chain=eachindex(found), both_from_A=mean.(found),
              changes=[count(!iszero, diff(x)) for x in found])
end
ordinary = deepcopy(ex.fit)
iterate!(ordinary, 200)
compare_sources(ordinary)
```

Both starting explanations have zero introductions during follow-up.
To see where the disagreement lies, ask the
[transmission pilot](transmission-pilots.md) to look for two cases
who share different parents in different chains.

```@example hot
joint = deepcopy(ex.fit)
pilot = tune_transmission(StableRNG(861), joint; warmup=16, sweeps=32)
pilot.diagnostics.shared_parents
```

For this pair, only four combinations need checking. The pilot can
include a joint parent draw. Check its plan and run it from the same
four starting points.

```@example hot
pilot.plan
```

```@example hot
iterate!(joint, 200, pilot.plan)
compare_sources(joint)
```

When many people were infectious at once, we can instead propose
one common source at a time. This choice needs both recipients to
share a local parent in the current history. Keep the ordinary
update so the two can also have different parents.

```@example hot
pair = deepcopy(ex.fit)
iterate!(pair, 200; moves=(ResampleSources(), ChangeSharedSource((ex.c,ex.d))))
compare_sources(pair)
```

For a separate comparison, give each starting point a group of four
replicas. A **replica** has a complete state and an independent random
stream. Here we try exchanges every second sweep. The initial state
is row one. Skip it when reading the saved draws.

```@example hot
run = TemperedMCMC(StableRNG(862), ex.fit; powers=(1,0.5,0.2,0), swap_every=2)
iterate!(run, 50; save_every=0)
iterate!(run, 200)
compare_sources(run.cold)
```

Continue with `iterate!(run, n)` so that all replicas advance together.
Use `run.cold` with the usual summary functions. For a plan containing
questions, use `question_draws(run.cold, run.plan)`. Set `distributed=true`
to run independent groups on workers. Start with one process when
memory is limited. Work grows with both the number of chains and
the number of powers. Saved histories grow only with the cold chains.

## Did the exchanges help?

```@example hot
diagnostics = tempering_diagnostics(run)
diagnostics.exchanges
```

Read `accepted` next to `changed`. Two identical states can always
exchange. Look for a gap between neighbouring powers where proposals
rarely succeed. A **round trip** follows a label from full weight to the
lowest weight and back. The label travels with a state across swaps.
It stays with the evolving replica between swaps.

```@example hot
combine(groupby(diagnostics.visits, :chain), :round_trips => sum => :trips)
```

These counters include unrecorded warmup. A round trip measures
movement between powers. The epidemiological question here is whether
**each cold chain** visited both sources. Also check dates, other
links, rates and [Monte Carlo uncertainty](diagnostics.md).

### Can the chains travel and still disagree?

Suppose one chain puts two infections on days 10 and 11 and another
puts them on days 18 and 19. Both give a gap of one day. The calendar
dates would lead to different weeks of contact tracing.

We tried tempering with a [transmission pilot](transmission-pilots.md)
on the simulated [outbreak of 100 people](../examples/phylo/phylo.ipynb).
Cases 35 and 82 were close together and had reports less than two days
apart. Across four groups, 97 round trips finished during recording.
Did the four cold chains agree?

| What we checked | R̂ | Bulk ESS |
| --- | ---: | ---: |
| Acquisition date of 82 minus that of 35 | 1.008 | 1,262 |
| Midpoint of the same two dates | 1.087 | 44 |
| Log likelihood of the sequences | 1.127 | 30 |

[R̂ and effective sample size](diagnostics.md) check agreement and
precision for each quantity. The chains moved the two dates together.
We would withhold the pooled date estimates. When two nearby cases
may be linked, check the gap, both dates and the source of each case.
The [comparison settings](https://github.com/jangevaare/Pathogen.jl/pull/66)
include 6,950 recorded sweeps per chain at fixed powers of 1, 0.86, 0.70
and 0.52. These results describe one simulation.

### Ask a pilot to choose the intermediate weights

```@example hot
trial = tune_tempering(StableRNG(681), ex.fit; swap_every=2,
                       warmup=20, sweeps=80, passes=2)
trial.exchanges
```

Each pass starts on private copies of the same input chains. The pilot
moves intermediate weights towards gaps with rare exchanges, then checks
them on the last pass. It keeps the number of levels and both endpoints
fixed. Start fresh with the resulting settings.

```@example hot
fresh = TemperedMCMC(StableRNG(682), ex.fit, trial.plan;
                     powers=trial.powers, swap_every=trial.swap_every)
@assert all(c -> length(c.draws) == 1, fresh.cold.markov_chains)
fresh
```

### What if two neighbours never exchange?

C and D have matching sequences. For each, outside exposure is 25 times
as strong as exposure from A. With 80 matching bases the full model
strongly favours A as a shared source. With no sequence evidence, two
introductions are much more plausible. The change in explanation occurs
close to zero weight. Evenly spaced weights can miss it.

```@raw html
<div class="pg-lab" data-activity="spacing"></div>
```

Try **8 matching sites**. Now the change occurs closer to the middle.
The figure uses exact probabilities and two successive adjustments
based on the sequence scores. A real pilot has to estimate them.

With the default `spacing=:auto`, the pilot normally uses the observed
fraction of exchanges that succeeded. If any neighbouring pair had
**no successful exchanges** after warmup, the pilot tries to estimate
the separation between levels using the sequence scores instead. Each
row in `trial.exchanges` reports the rule applied after that pass.

- `:swaps` adds one success and one failure at each gap. Take minus
  the log of this adjusted success fraction, split the total evenly
  by linear interpolation and move halfway to the suggested powers.
- `:distance` places more levels where the mean log likelihood changes
  sharply. It interpolates at equal distances along the current series
  of powers. A wide gap can hide where a change occurs.
- `:fixed` leaves two endpoints alone. `:measure` checks the final powers.

Set `spacing=:swaps` to reproduce the original count rule. Use
`spacing=:distance` to try the second rule even when all gaps have
successful exchanges. Both options use the same posterior in the
subsequent fit. A change in powers can change the sampled histories.

Inspect **every gap** on the last pass. The counts pool independent
groups. In production, check the groups separately. A gap with zero
exchanges after a short run can reflect chance. Try another pilot with
more sweeps, an extra intermediate power or a joint change of sources.
Compare how often the cold chains change the answer to your question
per minute, including the cost of any extra replicas.

#### Why compare sequence scores?

For neighbouring powers ``b>c``, write ``m_b`` for the mean log sequence
likelihood at power ``b``. At equilibrium the expected log ratio of a
proposed exchange, before capping the acceptance probability at one, is

``-J = -(b-c)(m_b-m_c).``

The normalizing constants cancel when adding the two directions of
Kullback–Leibler divergence, a measure of how much two probability
distributions differ. Their sum is ``J``. We use ``\sqrt{J}`` to measure
separation. The pilot averages scores at exchange times after warmup.
If sampling noise reverses the expected order of the means, the table
shows `missing` and that gap contributes zero distance. The pilot uses
the count rule if all distances vanish or any gap with no successes
lacks a positive distance. The distance does not determine a swap rate.
See the [statistical background](sampler-history.md).

The illustration has just two distinct sequence likelihoods. If
``F=(1+3\exp(-0.02\times3.5))^s`` for ``s`` matching sites, the
probability A infected both is
``p_b=F^b/(F^b+25^2+2\times25)``. Compare histories independently
drawn at powers ``b`` and ``c``. The only exchange with a chance of
rejection has A infecting both in the higher group alone.
Its probability is ``p_b(1-p_c)``, and the probability of proposing
the reverse is ``p_c(1-p_b)``. Subtract to obtain the average chance
of rejection, ``p_b-p_c``.

## Which outbreaks are worth the extra work?

| Field situation | What to try first |
| --- | --- |
| Several infectious contacts around the same time and a strong sequence match within a cluster | For a small number of possible parents, [draw them together](genetics.md). Tempering can help move a larger cluster between plausible sources. Look for changes to the sources in the cold chains. |
| The dates or covariates strongly favour one explanation while the sequences favour another | Compare a joint change of sources, dates or clock. Tempering only the sequence evidence leaves strong exposure differences in place. |
| Few sequenced cases or little genetic variation between plausible sources | Start with an ordinary fit. Extra replicas can spend most of their time on nearly the same distribution. |
| A long epidemic, recurrent infection, many infectious people or a large alignment | Time a pilot. Consider fewer levels or more sweeps per exchange. Track each acquisition separately. Check memory before adding workers. |
| An exposure is impossible, a sample predates its episode or a pinned date prevents reordering | Review the model and support. No weight permits an impossible history. Retain updates that change episode counts if those are uncertain. |

Use a graph PhyloILM or one of the original one-pass PhyloILMs. A
[`sampling_plan`](fit-api.md) can include joint moves, an alternative
parameter sampler or a schedule selected by a transmission pilot.
All within-replica settings stay fixed during a run. For a custom
transition, use `logtarget(problem, score)` and declare
[`supports_tempering`](fit-api.md) only after verifying its proposal
corrections at every power.

## Check the calculations

### Why is a split unlikely?

C acquires on day 1.5 and D on day 2.5. Samples arrive on days 3 and
3.5. With a shared parent the two branches have combined length
`(3 − 1.5) + (3.5 − 1.5) = 3.5` days in this model. Unrelated entry
cases or outside introductions have independent stationary bases.
For [JC69](genetics.md) with clock 0.02 per day, the ratio of the
probabilities of the eight observed matching sites is

``F = (1 + 3\exp(-0.02\times3.5))^8 \approx 43\,221.``

At weight ``β``, the four relative weights in order AA, AB, BA, BB
are ``(F^β, 1, 1, F^β)``. One specified shared source therefore has
probability ``F/(2F+2)`` at full weight. In the outside model, replace
B by independent introductions and set the ratio of outside to local
pressure to ``r=\sqrt{F}``. The four weights become
``(F^β,r,r,r^2)``. All other terms cancel in these fixed histories.
For a real outbreak the analyst must justify the root and exposure
models separately.

### An exact count at weight zero

In the [30-case example](reconstruction.md) everyone starts susceptible,
everyone eventually acquires infection and no one recovers during
follow-up. Each infectious person contributes a rate of 1/29 per day
to every susceptible person. Outside exposure adds 0.01 per day.
The first infection must come from outside.

After ``k`` acquisitions, the next infection comes from outside with
probability ``q_k = 0.01/(0.01+k/29)``. This depends only on how many
people are infectious. The names of the earlier cases, their sources
and the exact dates drop out. At weight zero the sequence data impose
no further restrictions here. All allowed histories have positive
sequence likelihood with this clock, root and sampling schedule.

We can therefore calculate the distribution of the number of
introductions by hand. Start with probability one on zero introductions.
For each infection, add one to the count with probability ``q_k`` and
leave it unchanged otherwise.

```@example introduction_count
function introduction_count()
    probability = [1.0]
    for k in 0:29
        q = 0.01 / (0.01 + k / 29)
        unchanged = [probability; 0.0]
        one_more = [0.0; probability]
        probability = (1 - q) .* unchanged .+ q .* one_more
    end
    return probability
end
p = introduction_count() # p[j+1] gives the probability of j introductions
@assert sum(p) ≈ 1 && p[1] == 0
@assert sum((0:30) .* p) ≈ sum(0.01 / (0.01 + k / 29) for k in 0:29)
(; mean=sum((0:30) .* p), one=p[2], three=p[4])
```

The expected count is 2.04. Exactly one introduction has probability
33.6% and exactly three have probability 19.9%. These are checks for
the auxiliary chains at **zero** weight. At full weight, related
sequences can change which introductions are plausible. Repeat the
derivation if people recover, contacts differ or the observations
supply direct evidence about the source.

### Why does the cold chain still target the posterior?

Let ``L(x)`` be the **log** sequence likelihood of a complete state.
At power ``β`` add ``βL(x)`` to the epidemic, observation, source and
prior log densities. Keep the same support at every level. At zero
we still require a well-defined genealogy and a finite sequence score.
For neighbouring powers ``β_i > β_j``, accept the exchange with probability

``\min\{1,\exp[(β_i-β_j)(L(x_j)-L(x_i))]\}.``

The other terms cancel because their weights agree at both levels.
This is the probability ratio for the product of the two target
distributions. Each exchange preserves that product. Alternating
disjoint pairs preserves the full product distribution, whose marginal
at power one is the posterior of interest. Saved scores retain the
original sequence log likelihood for [independent replay](computation.md).
