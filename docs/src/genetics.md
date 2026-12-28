# Dated sequences and recurrent infections

A **phylogeny** is a tree of shared ancestry. Its tips are the samples
in your study. Its branching points describe where lineages diverged.
A **molecular clock** relates the passage of time to genetic change.
In this model each possible transmission history implies a genealogy.
We use the probability of the sequence data on that genealogy to weigh
the history.

A `PhyloILM` retains one source per acquisition. A transmission joins two
infection episodes. A tree traces the ancestry of the **samples** carried
by those episodes. If A infects B and B later reinfects A, the two
episodes of A occupy different points in that tree.

## Specify the samples

Give each sample its own positive ID, roster index, collection time and
aligned `RNASeq` or `DNASeq`. Use a single sequence type and length for the
whole alignment. In an **alignment**, each column represents a
corresponding position across all samples. Collection and report dates can differ. Omit unsampled
episodes from the table, even when their onsets were reported.

```@example sequences
using Pathogen, StableRNGs, DataFrames, PhyloModels
import Pathogen: DiseaseGraph, Transition

graph = DiseaseGraph([:clear, :latent, :infectious], [
    Transition(:acquire, :clear, :latent; acquisition=true),
    Transition(:onset, :latent, :infectious),
    Transition(:recover, :infectious, :clear)
]; infectious=[:infectious])
pop = Population(DataFrame(name=["A", "B"]))
initial = [:infectious, :clear]
window = (0.0, 7.0)
rates = (acquire=SourceRates(0.2, [0.0 1.0; 1.0 0.0]), onset=1.0, recover=0.5)

samples = [SequenceSample(11, 1, 1.0, RNASeq("AACG")),
           SequenceSample(80, 1, 4.5, RNASeq("ACCG")),
           SequenceSample(81, 1, 6.0, RNASeq("ACCU"))]
clock(p) = JC69(p.λ)
data = GeneticData(clock, samples)
model = EpidemicModel(PhyloILM, graph, pop, initial, window, rates; genetics=data)
[(s.id, s.time) for s in samples]
```

The four-letter alignment is deliberately tiny. `JC69` is a nucleotide
substitution model with equal equilibrium frequencies and equal rates
between different bases. In this implementation, `JC69(λ)` gives each
of the three possible changes a rate of ``λ/4``. The total rate of
substitutions per site per time unit is ``3λ/4``. Each infection episode
carries one lineage. At transmission the lineage splits, with one
branch continuing in the source and another entering the recipient.
For a fixed clock rate, the shorter the total branch time connecting
two samples, the more likely their bases are to match. Try changing
the dates in the
[two-source example](reconstruction.md).

The model conditions on collection times. At each date the host must
occupy an episode state, here `:latent` or `:infectious`. A sample at
acquisition belongs to the new episode. A sample at recovery requires
the destination state to remain in the episode. Sampling and
transmission can coincide, with a zero-length branch between them.

The sample ID stays with the observation. Every replay looks up the
episode active at collection, including after inserting or deleting
earlier episodes. Across posterior draws this accounts for uncertainty
in which episode produced the sample. Each history must identify a
single active episode per host. Overlapping infections and uncertain
collection dates require a different observation model.

## Inspect one genealogy

```@example sequences
h = History(graph, initial, window, [
    Event(31, 2, :acquire, 1.0), Event(32, 2, :onset, 1.5),
    Event(16, 1, :recover, 2.0), Event(19, 1, :acquire, 4.0),
    Event(74, 1, :onset, 5.0)])
links = [Transmission(EpisodeID(2, 31), EpisodeID(1, 0)),
         Transmission(EpisodeID(1, 19), EpisodeID(2, 31))]
p = (λ=0.3,)
score = replay(model, h, p; sources=links)
part = first(genealogy(model, h, links))
@assert part.episodes[11] == EpisodeID(1, 0)
@assert part.episodes[80] == part.episodes[81] == EpisodeID(1, 19)
@assert isfinite(score.genetic)
(score.epidemic, score.source, score.genetic)
```

B has no sample but connects both episodes of A. The tree keeps this
ancestry and prunes branches with no sampled descendants. In each
component `part.leaves` maps sample IDs to nodes. Sampling and transmission
may share a date. A zero-length branch has the identity substitution
matrix, so contradictory bases there have zero support.

### Check the same tree in R

All three samples came from A. Sample 11 represents the first
episode. Samples 80 and 81 represent the second. Label the tips by
sample ID so that these separate observations remain distinguishable.

Keep A’s first recovery on day 2 and second onset of infectiousness
on day 5. Try moving the second acquisition from day 2.5 to day 4.5.
The later date coincides with sample 80. Under the model that sample
belongs to the new episode.

```@raw html
<div class="pg-lab" data-activity="lineage"></div>
```

The day of reinfection changes the time spent waiting for each event.
While A is susceptible, the acquisition rate is 1.2 per day. Once A
is infected the onset rate is 1.0 per day. B’s recovery rate stays
fixed. Delaying the second acquisition by one day therefore multiplies
the epidemic likelihood by ``\exp(-0.2)``, about 0.82. The source stays
the same and so does its conditional probability. The genetic score
stays the same because there is a single line of ancestry between
samples 11 and 80 with one constant clock.

For this check you can draw the tree as three branches meeting at
sample 80. Under JC69, the base frequencies are constant and changing
the direction in which you read a branch leaves its joint probability
unchanged. This lets us place the root at this meeting point when
calculating the sequence likelihood. Transmission still has a direction.

| Sample | Day | Time from the meeting point | Sequence |
|:--|--:|--:|:--|
| 11 | 1.0 | 3.5 days, tracing back through B | AACG |
| 80 | 4.5 | 0 days | ACCG |
| 81 | 6.0 | 1.5 days | ACCU |

[phangorn](https://cran.r-project.org/web/packages/phangorn/refman/phangorn.html#pml)
uses branch lengths in expected substitutions per site. Multiply each
duration by ``3λ/4``. In the R example replace the RNA symbol U with its
DNA counterpart T. `pml` evaluates these fixed lengths. Optimizing them
would answer a different question.

```r
library(phangorn)
tree <- ape::read.tree(text="(s11:3.5,s80:0,s81:1.5);")
dna <- rbind(s11=c("A","A","C","G"),
             s80=c("A","C","C","G"),
             s81=c("A","C","C","T"))
data <- phyDat(dna, type="DNA")
fixed <- function(lambda) {
    scaled <- tree
    scaled$edge.length <- tree$edge.length * (3 * lambda / 4)
    as.numeric(logLik(pml(scaled, data, model="JC")))
}
sapply(c(0.03, 0.1, 0.3, 1), fixed)
```

```@example sequences
[replay(model, h, (λ=rate,); sources=links).genetic
 for rate in (0.03, 0.1, 0.3, 1.0)]
```

For `λ=0.3`, the log likelihood of the sequences is about **−12.721**.
At each site the base at sample 80 has probability 1/4. Each of the
two other samples matches it at three sites and differs at one.
Multiply the four probabilities of 1/4 by the eight branch probabilities
from the [two-source calculation](reconstruction.md). We checked all
four rates with this calculation, Julia and phangorn 2.8.1. The log
likelihoods agreed to within ``10^{-10}``.

This checks the genetic part of the score, conditional on this tree,
the alignment and the clock. Epidemic rates, parent probabilities and
observations enter separately.

### What connects separate introductions?

By default every entry episode and external introduction starts an
independent tree with the substitution model's stationary distribution, the distribution of bases
that stays the same as time passes.
An entry lineage begins at the process start, an external lineage at its
acquisition. Log likelihoods add over sampled trees. Use
`GeneticData(clock, samples; root=-1.0)` to specify a shared stationary
ancestor at an explicit date at or before entry.
This is an assumption about how introductions are related. A shift
of the shared root can alter evidence for their relationship.

The one-pass `generate(Tree, events, observations, network)` adapter
preserves the legacy shared origin. It uses the first finite event,
falling back to the earliest finite sample and then zero. An entry
sample marked `-Inf` is placed at that origin. A report without a sequence
adds no leaf. This convention permits a dated report after removal for
the same one-pass episode. A finite sample before the origin is invalid.
Selecting `root=:first_jump_reports` opts into both the report-date and clock
conventions. It is available only for SI, SIR, SEI and SEIR. On a
recurrent course a sample in a gap between episodes has zero support.
Use an independent or explicitly dated shared root.

## Estimate the clock and sources

```@example sequences
rng = StableRNG(61)
fit = MCMC(model; parameters=p, priors=(λ=Gamma(2, 0.1),))
start!(rng, fit; history=h)
iterate!(rng, fit, 30; moves=(ResamplePath(), ResampleSources(), UpdateParameters()))
draw = last(first(fit.markov_chains).draws)
forest = genealogy(model, draw)
rows = history_draws(fit, 1)
attribution = source_probabilities(fit, 1; episode=1)
(length(forest), draw.parameters, draw.score.genetic)
```

These few iterations illustrate the calls. Consider a **joint** update
of clock and risks when the parameters move together, or separate
**split** updates when the clock needs a different proposal scale. Inspect
the clock, dates, directions of transmission and genetic log likelihood
across chains. See [the worked phylogenetic analysis](../examples/phylo/phylo.ipynb)
and [sampling strategies](choosing.md).

For a fixed clock, use
`GeneticData(JC69(0.3), samples)` and omit the clock parameter and prior.
A substitution callback receives the same named tuple as the hazards
and can return `nothing` for unsupported parameters. For example, use
`p -> p.λ > 0 ? JC69(p.λ) : nothing` if a proposal can cross zero.
Choose a prior on positive rates. A one-pass fit gives an invalid
built-in rate zero probability even if its prior extends below zero.
This check still applies at zero sequence weight.

For a single history, `source_probabilities(model, h, p; sources=links)`
conditions on all other parents in each row. `ResampleSources()` selects
one acquisition uniformly and enumerates its eligible parents. Each
weight combines the conditional source weight with the likelihood of
the entire induced forest. Use the retained links in a single draw for
questions about a cluster. The fit summary averages conditional source
probabilities over draws containing the requested acquisition and
reports its occurrence probability separately.

For a long alignment with many infectious contacts, try
`ResampleSources(proposals=4)` or name a particular recipient with
`ResampleSources(i; episode=k, proposals=4)`. This compares the current
parent with [a few alternatives](transmission-pilots.md). The current
parent can persist for several steps. The default remains a draw
from the full conditional. Either choice holds infection dates fixed.

### When two parents need to change together

If two people have matching sequences, changing the parent of just
one can make their match very unlikely. In a small household you can
try `ResampleSources((i,j))`. This Gibbs update draws both parents
together, holding all other links, dates and parameters fixed. The
probability of each pair is proportional to its two source probabilities
times the sequence likelihood of the resulting tree. A pair of people
with three and four eligible sources needs twelve tree evaluations.
That cost can be prohibitive near peak prevalence.

For group updates the default `max_assignments=64` counts combinations.
If an episode is absent or there are too many combinations, the move
leaves the state unchanged. Keep other moves in the schedule. For a
[weighted fit](annealing.md), you can also sum over the group when
calculating particle weights or reporting the final answer.

## Reusing parts of a tree

For each alignment column, [Felsenstein's pruning algorithm](https://doi.org/10.1007/BF01734359)
works from the sampled tips towards the root. At each branch point it
computes how likely the observations below it would be for each possible
ancestral base. Moving a date or changing a parent can change the
genealogy. Pathogen reconstructs it for scoring. For supported substitution models,
it can reuse a calculation below a branch when the samples, sequences,
structure and child branch lengths agree. Each chain keeps its accepted
calculation separate from a proposal. A rejected change cannot replace it.
A site is one column of an aligned set of sequences. Sites with identical
columns have the same likelihood under this model. Pathogen counts them
together. Large alignments are scored in blocks of distinct patterns.
Each cached forest has a 64 MiB matrix budget and a separate 64 MiB limit
on copies of sequence data. Allow room for both the accepted and proposed
forests, the original sequences, the trees and temporary arrays. Full
`replay` provides an independent score without the sampler's cache.

## Simulate sequences

```@example sequences
generator = EpidemicModel(PhyloILM, graph, pop, initial, window, rates;
                          genetics=GeneticData(clock))
sim = simulate!(rng, Simulation(generator, p))
# These collection times illustrate sampling at entry and at each acquisition.
schedule = [SequenceSample(1, 1, 0.0)]
for e in acquisitions(sim.history)
    push!(schedule, SequenceSample(length(schedule) + 1, e.individual, e.time))
end
generated = observe(rng, sim, schedule; seq_len=20)
trees = genealogy(sim.history, sim.sources, generated)
length(trees)
```

`generated` contains the substitution specification and samples. Pass it
as `genetics` to another model. When collection itself reveals event
dates, encode those date constraints separately in a fit. The sequence
likelihood does not model how sampling times were chosen.

## Check a 30-case genealogy in R

The [comparison with outbreaker2](reconstruction.md) changes several assumptions at once.
For a check with the **same** model and data in Julia and R, fix a
collection of trees and ask only how well each tree and its clock
explain the sequences. In R we calculate the probability directly
and also ask [phangorn](https://cran.r-project.org/web/packages/phangorn/refman/phangorn.html#pml)
to calculate it.

Run this short check from the repository root in the documentation
environment. It saves two trees from each of four chains. The starting
trees help test the calculations. We exclude them when summarizing a
posterior.

```julia
using Pathogen, CSV, DataFrames
include("docs/examples/dates-and-parents/reconstruct.jl")
fit = DatesAndParents.run_fit(; warmup=2, sweeps=4, every=2)
include("docs/examples/dates-and-parents/trees.jl")
tables = FixedTrees.table(fit)
folder = "docs/examples/dates-and-parents/output"
@assert nrow(tables) == 8
mkpath(folder)
CSV.write(joinpath(folder, "trees.csv"), tables)
```

The [Julia helper](../examples/dates-and-parents/trees.jl) writes the
tree in **Newick** notation. Nested parentheses group branches.
The number after each tip or group gives the length of its branch in
days. We use sample IDs as labels. If a lineage passes through an
unsampled host without splitting, we add the successive durations. A
stem shared by all samples can be left out under this equilibrium JC69
model. For a model where the state at the root matters, check that
assumption before adapting the helper.

With R packages `ape` and `phangorn` installed, run the
[R script](../examples/dates-and-parents/trees.R) from the repository
root.

```sh
cd docs/examples/dates-and-parents
Rscript --vanilla trees.R
```

The script restores the 10,000 alignment columns. It keeps the sites at
which all samples agree. Omitting them would change the clock estimate.
The two columns of differences compare Julia and phangorn with the
direct R calculation. Values close to zero mean that the programs give
the same log likelihood at that tree.

### Why does a branch of zero days matter?

Suppose a person gives a sample at the moment of transmission.
No time passes along one of the branches. Under JC69 there is **no
chance of a change on that branch**. Even a tiny numerical probability
of a change can matter when all the other ways to explain a sequence
pattern are very unlikely.

In the direct calculation, the probability of a change from one base to
a *specified* other base over `d` days is `(1 - exp(-clock*d))/4`.
We use `-expm1(-clock*d)/4`. This gives exactly zero at zero days and
avoids subtracting nearly equal numbers for short branches. The script
starts at the tips. At each split it multiplies the contributions from
the branches, one possible ancestral base at a time. At the root it
averages over the four bases.

On the eight trees above, the largest absolute difference in log
likelihood between Julia and direct R was below ``8 \times 10^{-10}``.
With phangorn 2.8.1 it was about 0.00011. We reproduced the difference
using the [matrix calculation in that version](https://github.com/cran/phangorn/blob/2.8.1/src/ml.c#L204-L226).
At zero days, rounding left some probabilities of change as large
as ``3.9 \times 10^{-16}``. Using the exact no-change matrix there
reduced the largest difference to about ``1.1 \times 10^{-8}``. Results
can vary with the software version and the trees.

In a second check, we rebuilt 44 trees from the [longer fit](reconstruction.md)
using the saved dates and parents. All three calculations agreed within
``5 \times 10^{-10}`` on those trees. These checks test how the programs
**score a given tree**. They say little about how efficiently a sampler
explores different trees.
