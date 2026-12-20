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
using Pathogen, StableRNGs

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
matrix, so contradictory bases there have zero support. With Plots installed,
`plot(part.tree)` shows branch lengths on the collection time scale.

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
Selecting `root=:legacy` opts into both the report-date and clock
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
and can return `nothing` for unsupported parameters.

For a single history, `source_probabilities(model, h, p; sources=links)`
conditions on all other parents in each row. `ResampleSources()` selects
one acquisition uniformly and enumerates its eligible parents. Each
weight combines the conditional source weight with the likelihood of
the entire induced forest. Use the retained links in a single draw for
questions about a cluster. The fit summary averages conditional source
probabilities over draws containing the requested acquisition and
reports its occurrence probability separately.

## Reusing parts of a tree

Moving a date or changing a parent can change the genealogy. Pathogen
reconstructs that genealogy for scoring. For supported substitution models,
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
