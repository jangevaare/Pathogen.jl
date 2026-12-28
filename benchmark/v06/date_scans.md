# How many dates get a chance to move?

The [date experiment](date_scans.jl) compares three ways to select dates
in the teaching studies. Each uses the original population, exposure
model and evidence. We hold parameters at the study's starting values
to isolate date updates. Each comparison starts with the same supported
history per seed. We use two independent starts and shuffle the order of
the three runs for each. This is a controlled benchmark. The fitted
analyses use a measured recommendation and update parameters too.

## Equal numbers of proposals

The comparison spends the same number of **date attempts** on each
method. A batch visits the square root of the
number of movable dates, rounded up. A pass
visits them all in shuffled order. Take the least common multiple of
these two sizes as the budget so each method runs a whole number of
sweeps. The Gaussian proposal width is 5% of the study window throughout.
All methods decide on each date separately and keep rejected states.

The table averages the two runs in the [individual results](date_scans.csv).
Changes include repeated moves of the same date. Untouched dates are
those never tried. Days moved is the mean absolute difference between
each final date and its start. Allocations include temporary workspace.
No intermediate draws were saved.

| Study | Roster | Scan | Attempts | Changes | Untouched | Days moved | Seconds | MiB allocated |
|:--|--:|:--|--:|--:|--:|--:|--:|--:|
| Hagelloch | 16 | single | 336 | 175.5 | 0 | 1.33 | 0.0191 | 9.09 |
| Hagelloch | 16 | batch | 336 | 176 | 0 | 1.34 | 0.0118 | 6.99 |
| Hagelloch | 16 | pass | 336 | 187 | 0 | 1.28 | 0.0125 | 6.81 |
| Hagelloch | 188 | single | 1128 | 283.5 | 93 | 0.67 | 1.1480 | 195.38 |
| Hagelloch | 188 | batch | 1128 | 268.5 | 71 | 0.62 | 0.9003 | 120.48 |
| Hagelloch | 188 | pass | 1128 | 283 | 0 | 0.70 | 0.8176 | 116.78 |
| Tomato | 42 | single | 28 | 23.5 | 1.5 | 2.06 | 0.0006 | 0.36 |
| Tomato | 42 | batch | 28 | 20 | 1.5 | 1.53 | 0.0004 | 0.27 |
| Tomato | 42 | pass | 28 | 22 | 0 | 2.83 | 0.0004 | 0.27 |
| Tomato | 520 | single | 2826 | 2290 | 0 | 4.08 | 5.5069 | 315.69 |
| Tomato | 520 | batch | 2826 | 2315.5 | 0 | 3.99 | 1.3343 | 231.60 |
| Tomato | 520 | pass | 2826 | 2303.5 | 0 | 4.08 | 1.3422 | 227.18 |

At Hagelloch the full roster gave 564 movable dates. The two shuffled
passes attempted every date twice. Independent single attempts left
92 and 94 dates untouched. Both approaches changed about a quarter
of the attempted dates. In the full greenhouse study all three
methods reached every date within 2,826 attempts. Grouping the work
reduced elapsed time and allocations on this machine. The full chain
also updates parameters between sweeps. Equal date effort therefore
does not imply equal precision for a rate. Check the study's measured
comparison and production diagnostics for that question.

## Reproduce the comparison

Run from a checkout with the documentation environment instantiated.

```sh
export OPENBLAS_NUM_THREADS=1
export JULIA_LOAD_PATH="@:@stdlib"
julia --project=docs -t1 -O0 benchmark/v06/date_scans.jl > scans.csv
```

The measurements used Pathogen 0.6.0 at `3a4065f`, Julia 1.13.5,
DataFrames 1.8.3, CSV 1.3.0 and one thread on a shared Emerald Rapids
host. Seeds 2201 and 2202 generate the initial histories. The scan
stream uses the seed plus the number of attempts per sweep. One
disposable sweep per method precedes timing. The CSV includes remaining
compilation time measured by Julia, at most 0.006 seconds in these runs.
Timings vary with concurrent work. Each final state passed a fresh
log-target check. Two starts are useful for checking the calculation
but insufficient for stable performance estimates.
