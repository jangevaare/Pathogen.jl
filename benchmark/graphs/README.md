# Transmission graph comparison

Pathogen uses `network_statistics(network, events)` to compute the largest
weak transmission cluster and maximum direct secondary cases from each draw.
It scans the internal sparse columns once, counts recipients by source, and
joins weak components with a disjoint-set array. The sampler keeps its existing
`internal[source, recipient]` representation and population IDs.

`population_size` covers the whole population. Use `infected_count` as the
denominator for the share of cases in the largest cluster. In SEI and SEIR, a
case enters that denominator at exposure. In SI and SIR, it enters at infection.
An acquired case without internal edges counts as a one-person cluster.
Acquisition time separates initial cases at `-Inf` from outside introductions
at finite times. Outside introductions each have their own root.

Summarize the statistics after computing them on every retained network draw.
A union of the two sampled paths `1 → 2 → 3` and `1 → 3 → 2` has a cycle
between 2 and 3. Its maximum number of direct recipients is two, whereas both
draws have a maximum of one.

## Reproduce the comparison

From the Pathogen repository root, run the comparison in a temporary Julia
environment so the Graphs dependency stays with the benchmark.

```sh
graph_env=$(mktemp -d)
cp benchmark/graphs/Project.toml "$graph_env/"
JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 \
  julia --startup-file=no --project="$graph_env" -e 'using Pkg; Pkg.develop(path=pwd()); include("benchmark/graphs/compare.jl")'
```

The script compares the public Pathogen summary against
`weakly_connected_components` and outneighbors on a `SimpleDiGraph` built from
the same sparse matrix. A snapshot preserves all original vertex IDs, including
isolates. The script verifies identical summaries and neighbor counts and
checksums for every timed fixture. [Graphs.jl matrix constructor](https://juliagraphs.org/Graphs.jl/stable/core_functions/simplegraphs/) · [Weak components](https://juliagraphs.org/Graphs.jl/stable/algorithms/connectivity/)

## Measurements

Julia 1.13.5, Graphs 1.15.0, one Julia thread and one BLAS thread on a shared
Linux x86-64 Xeon Gold 5118 host. Each population size uses eight seeded SI
histories recording acquisition for half the population. Median internal
edge counts are 46.5, 479, and 4,792. The table gives median elapsed microseconds per
draw from nine warmed batches. Each neighbor measurement includes 16 fixed
vertex queries for that draw. Batches repeat the indexed neighbor queries to
reduce timer overhead. Individual timings can vary with load and collection.

| Operation | 100 people | 1,000 people | 10,000 people |
| --- | ---: | ---: | ---: |
| Direct Pathogen summary | 1.10 | 26.9 | 274 |
| Graphs summary with existing snapshot | 12.6 | 151 | 1,971 |
| Graphs summary with conversion each draw | 21.0 | 211 | 2,328 |
| Convert CSC to Graphs snapshot | 5.69 | 115 | 866 |
| Build transposed CSC | 0.74 | 11.6 | 106 |
| Incoming neighbors in CSC | 0.052 | 0.055 | 0.068 |
| Incoming neighbors in Graphs snapshot | 0.036 | 0.050 | 0.056 |
| Outgoing neighbors by scanning CSC | 3.90 | 66.7 | 1,192 |
| Outgoing neighbors in transposed CSC | 0.049 | 0.052 | 0.060 |
| Outgoing neighbors in Graphs snapshot | 0.042 | 0.046 | 0.054 |

At 1,000 people, the sparse adjacency object retained 12,479 bytes and the
Graphs snapshot retained 96,188 bytes by `Base.summarysize`. Building the
Graphs snapshot allocated about 121 KB. The direct summary allocated about
16 KB per draw, the Graphs summary about 139 KB with a snapshot, and the
Graphs summary with conversion about 260 KB. A transposed CSC object retained
the same number of bytes as the original CSC.

The direct summary is faster and allocates less on these sparse draws.
It tracks component sizes, while Graphs returns a collection of vertex IDs
for every component. Individual outgoing queries are expensive on the original CSC because sources
occupy rows. A transposed CSC or a Graphs snapshot is useful when repeatedly
traversing outgoing neighbors of a fixed draw. For general graph algorithms,
`SimpleDiGraph(network.internal)` gives Graphs users a snapshot on demand.
The sparse summary runs during diagnostics, outside the sampler's proposal loop.

The resolved Julia 1.13.5 comparison environment included Graphs, ArnoldiMethod,
Inflate, and SimpleTraits in addition to Pathogen's dependency closure.
Graphs 1.15 requires Julia 1.10 or newer. The registry permits the Graphs 1.5
series on Julia 1.1. The sparse Pathogen summary uses existing standard libraries
and retains the package's Julia compatibility. [General registry compatibility](https://github.com/JuliaRegistries/General/blob/master/G/Graphs/Compat.toml)
