# Piecewise-constant history replay

Run the [benchmark script](history.jl) from the package root with the package environment instantiated. See the [revision table](validation.md#matching-benchmark-revisions) for the corresponding commits on this branch.

```sh
OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --project=. benchmark/history.jl 100 200 400
PATHOGEN_HISTORY_SOURCES=all OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 \
  julia --project=. benchmark/history.jl 100 200
```

Every representation scores the same fixed SIS histories. The first person starts infectious. Other people acquire infection and recover at fixed times spread across the process window. Each population size has a history with 16 jumps and a history with roughly one jump per person. The script checks each replay score against full lazy replay. It also replays the final retained history of each fit with the full calculation and checks its posterior score.

The pair kernel multiplies the source's shedding and the recipient's susceptibility, then divides by one plus their distance. Potential sources share a location, so the distance multiplier can be included in a recipient factor. The default fixture limits positive shedding to eight people and the dense fixture lets everybody shed. The sparse candidate list includes every possible positive pair for each recipient.

Positions, distances, factors, rates and event times use `Float64`. States are symbols, and sparse candidates use integer roster indices. The same roster table and graph are used across all rate representations.

| Representation | Computation |
| --- | --- |
| `full_lazy` | Checks all currently infectious sources and evaluates the distance kernel on demand. |
| `sparse_lazy` | Restricts the same lazy kernel to exact structural support. |
| `dense_rates` | Precomputes an `n × n` matrix of pair rates. |
| `dense_distances` | Precomputes an `n × n` distance matrix and evaluates the pair rate on demand. |
| `factorized` | Uses the library's exact product of recipient and source factors. |
| `total_only` | Supplies a callback that sums shedding over the known potential sources and returns a total acquisition rate. |

Model construction includes the rate representation, and `dense_distances` includes building its distance matrix. All variants start from the same roster table and fixed history, constructed before timing. Replay reuses a warmed workspace. Fit time includes constructing and starting a fresh chain and eight whole-person updates for one fixed hidden person. The chain starts from the fixed history and uses the same seed for each representation. These short fits measure runtime and allocation cost.

The script reports the minimum elapsed time and minimum allocated bytes across three repetitions after one warmup per measurement. `Base.summarysize` estimates the retained Julia objects for each model and warmed workspace. Per-draw bytes are the increase in `Base.summarysize` between keeping the initial draw and keeping the full chain, divided by the number of added draws. Allocation counts include temporary work as well as retained objects.

## Results

The run used Pathogen source revision `857062dba629cff244fa5f7a8c25ce25e9918107`, Julia 1.13.5 and seed `147229`. Julia and OpenBLAS each used one thread. The benchmark process was pinned to one logical CPU of an Intel Xeon Gold 5118 at 2.30 GHz on x86-64 Linux. The shared container had a four-CPU quota and an 8 GiB memory limit. All 36 sparse-support rows and 24 dense-support rows passed the score checks. The sparse and dense commands took 28.696 s and 20.114 s respectively, including startup and warmup.

### Eight potential sources and 400 jumps in 400 people

| Representation | Setup ms | Setup allocated B | Model B | Replay ms | Replay allocated B | Fit ms | Fit allocated B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `full_lazy` | 0.008 | 4,920 | 15,813 | 52.420 | 76,992 | 493.702 | 3,512,528 |
| `sparse_lazy` | 0.029 | 10,064 | 20,061 | 14.177 | 89,824 | 131.248 | 3,922,656 |
| `dense_rates` | 1.572 | 1,286,664 | 1,295,845 | 24.047 | 57,744 | 242.383 | 2,879,296 |
| `dense_distances` | 1.246 | 1,286,904 | 1,295,861 | 55.814 | 70,576 | 531.291 | 3,301,408 |
| `factorized` | 0.013 | 8,080 | 19,045 | 4.117 | 51,328 | 52.375 | 2,656,288 |
| `total_only` | 0.010 | 8,080 | 19,149 | 2.998 | 51,328 | 28.864 | 2,656,320 |

The distance matrix accounts for 1,280,048 retained bytes. The full lazy and dense variants used 20,528 workspace bytes. Sparse, factorized and total-only used 16,208 bytes. Each representation averaged 16,320 additional retained bytes per draw.

### 200 potential sources and 200 jumps in 200 people

| Representation | Setup ms | Setup allocated B | Model B | Replay ms | Replay allocated B | Fit ms | Fit allocated B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `full_lazy` | 0.005 | 3,312 | 9,413 | 7.453 | 38,592 | 72.533 | 2,065,936 |
| `sparse_lazy` | 0.577 | 1,206,784 | 873,461 | 69.293 | 45,024 | 612.184 | 2,274,416 |
| `dense_rates` | 0.400 | 323,080 | 329,445 | 3.434 | 28,944 | 36.605 | 1,748,272 |
| `dense_distances` | 0.312 | 323,320 | 329,461 | 6.448 | 35,376 | 64.216 | 1,960,048 |
| `factorized` | 0.009 | 4,864 | 11,045 | 1.182 | 25,728 | 18.657 | 1,639,120 |
| `total_only` | 0.008 | 4,864 | 12,685 | 11.320 | 25,728 | 104.070 | 1,639,152 |

The distance matrix retains 320,048 bytes. Workspace storage ranged from 14,608 to 15,728 bytes. Each additional draw retained 8,320 bytes on average. Explicit candidate lists cost more memory here because they store almost a full roster of potential sources for every recipient. The factorized model pools shedding over the infectious roster once per interval. Its replay took 1.182 ms, while the total-only callback scanned the potential sources for each susceptible person and took 11.320 ms.

### Scaling with the roster and history

There are eight potential sources at every population size. Replay times are in milliseconds and retained sizes are in bytes.

| People | Jumps | Full lazy | Sparse lazy | Factorized | Total only | Full lazy and dense workspace B | Other workspace B | Additional B per draw | Stored distance matrix B |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 16 | 0.074 | 0.194 | 0.045 | 0.041 | 4,328 | 4,208 | 1,572 | 80,048 |
| 100 | 100 | 1.003 | 0.907 | 0.291 | 0.257 | 5,328 | 4,208 | 4,320 | 80,048 |
| 200 | 16 | 0.170 | 0.456 | 0.103 | 0.090 | 14,728 | 14,608 | 2,368 | 320,048 |
| 200 | 200 | 6.963 | 5.387 | 1.075 | 0.921 | 15,728 | 14,608 | 8,320 | 320,048 |
| 400 | 16 | 0.337 | 0.829 | 0.194 | 0.180 | 16,328 | 16,208 | 3,968 | 1,280,048 |
| 400 | 400 | 52.420 | 14.177 | 4.117 | 2.998 | 20,528 | 16,208 | 16,320 | 1,280,048 |

With `n` people and `e` jumps, full lazy and dense replay gather the infectious roster once per interval. Each susceptible person then visits every infectious source. The cost per interval is `O(n + S I)`, where `S` and `I` denote the numbers susceptible and infectious. The worst-case replay cost is `O((e + 1) n²)`. Sparse replay visits up to `k` candidate sources per recipient, and the total-only callback scans the same potential sources, with cost `O((e + 1) n k)`. Factorized replay pools the source contribution once per interval and takes `O((e + 1) n)` work for this kernel.

Precomputed rates and distances each retain an `n × n` matrix. Candidate storage can also grow quadratically when almost all pairs are possible. Workspaces retain rate vectors that scale with the roster for this graph. Unrestricted pair replay also uses a linear scratch vector of infectious indices. Marginal draws retain their histories, which scale with the roster and number of jumps.

These timings depend on the rate kernel, number of structurally possible pairs and chain workload. The fit benchmark uses a single hidden person, fixed parameters and eight sweeps. It measures computational cost under that configuration. The allocated byte counts describe Julia allocation traffic, and the retained sizes describe reachable objects estimated by `Base.summarysize`.

### Paired replay optimization probe

A separate run applied the rate-evaluation change to revision `05e377893ef5a782fffcdef3ed159de4d50b5a7f` and measured the same workload before and after, with 200 people, 200 jumps and eight potential sources. Specializing the callback on its concrete type reduced total-only replay allocation from 1,465,680 to 25,728 bytes. Replay fell from 5.138 to 0.912 ms and fit time from 37.545 to 10.311 ms. Gathering infectious indices once per interval reduced full lazy replay from 58.557 to 6.993 ms and the fit from 535.574 to 71.881 ms. The full lazy workspace grew from 14,608 to 15,728 bytes. All 24 shared benchmark rows agreed at the printed log-score precision.
