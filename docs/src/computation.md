# Computing rates efficiently

Two features of a study determine much of the work. How many people
can affect the rate of each infection? How often do those contributions
change? A long chain of households with few contacts between them can
be easier to score than a smaller classroom in which everyone mixes.

## Match storage to the contacts

An **eligible source** at a particular instant is infectious just
before the acquisition, can affect that recipient and is a different
person. A **potential source** might become eligible if the dates
change. Reserve sparse storage for links that can be ruled out under
every allowed history and choice of parameters.

| Rates supplied to `EpidemicModel` | What Pathogen evaluates and stores |
| --- | --- |
| Total hazard | `ILM` uses one exit rate per applicable transition and person. It needs no distances, pair buffer or source draws. Attribution requires additional information. |
| `SourceRates(external, pair)` with a function | Compute pairs on demand. A full evaluation can visit all eligible sources for every susceptible person. |
| `SourceRates(external, pair; candidates=lists)` | Store lists of potential sources and index their possible recipients. Use this when the omitted pairs are always zero. |
| A sparse matrix as `pair` | Read the stored entries of each recipient's column. A dense matrix can be faster when almost everyone can contribute. |
| `FactorizedRates(recipient, source)` as `pair` | Pool active weights for a full product. At each jump, update the pools for constant or vector factors in the normal numerical range with disjoint donor and recipient states. Self-transmission is excluded even when infectious people can acquire another infection. |
| A dense matrix as `pair` or precomputed pair covariates | Pay for setup once. Each dense matrix has one entry per ordered pair, even when sources are integrated out. |

A pair matrix uses `pair[j,i]` for source `j` and recipient `i`.
The equivalent function uses `pair(p, pop, i, j, states, period)`.
Include a decomposition for every acquisition if you want to
[recover sources](../examples/attribution/attribution.ipynb). Self-transmission is excluded.

A contact between two people can be a poor candidate for one history
and the only possible source for another. Dropping a small positive
rate changes the model. For dense storage count the cost of every
covariate. One matrix of 64-bit numbers takes about 8 MB for 1,000
people and about 800 MB for 10,000, before workspaces or worker copies.

Rates use `Float64`. A positive input or product of pair factors that
rounds to zero raises a `DomainError` when evaluated. Rescale rates,
durations and priors together if you change time units. Check calculations
inside a custom rate function too. Once it returns zero the model cannot
distinguish a lost contribution from an impossible contact.

## Separate the unknown rate from what it multiplies

In the [four-person example](software.md), the first two acquisitions
occur with one and then two infectious people present. We know the
person-time and pair-time from a single history. If the dates stay
fixed, we can use them for many choices of the parameters.

```@example speed
using Pathogen, LinearAlgebra, DataFrames
people = Population(DataFrame(id=1:4))
W = ones(4, 4) - I
pressure = SourceRates(RateFormula(:outside), RateFormula(:beta) * W)
disease = SIR(pressure, RateFormula(:gamma))
m = ILM(people, disease; initial=[:I, :S, :S, :S], window=(0, 6))
h = History(m, [
    Event(1,2,:S => :I,1), Event(2,3,:S => :I,2),
    Event(3,1,:I => :R,3), Event(4,2,:I => :R,4), Event(5,3,:I => :R,6)
])
p = (outside=0.1, beta=0.2, gamma=0.5)
prepared = prepare_rates(m, h)
problem = InferenceProblem(m; parameters=p)
@assert prepared(p) ≈ loglikelihood(problem, EpidemicState(h))
prepared.backends
```

`RateFormula` supports sums, products and small nonnegative integer
powers. This restricted algebra lets Pathogen recognize and reuse the
parts of the likelihood that stay fixed when rates change. A
**gradient** gives the change in the log density per small increase
in each parameter, holding the others fixed. Here each of three
removals contributes ``1/\gamma`` to the derivative. Ten days at risk
of removal contribute ``{-10}``.

```@example speed
result = rate_gradient(prepared, p)
@assert result.gradient.gamma ≈ 3/p.gamma - 10
result
```

These derivatives are on the original parameter scale. Inputs used only
inside a coefficient are held fixed. For a joint epidemic and source
score, pass `sources=links` to `prepare_rates`. Supply those links in
a genetic fit. Observation, genetic and parameter-prior terms are
separate. See [direct draws of rates](sampling.md) for when you can
sample without a random walk.

A standalone preparation is a **snapshot**. Rebuild after changes to the
data, graph, history, parents, network prior or coefficient inputs.
Use strictly positive formula parameters at evaluation. For extreme
scales, zeros in those parameters or unrestricted callbacks, use
`loglikelihood`. Fixed zero coefficients such as the diagonal of `W` are fine.

### Large matrices

A dense calculation can group events for a matrix multiplication and
then correct the contributions of jumps inside each block. Events
retain their original continuous dates and order.

- With `backend=:auto`, a one-pass course can use `:intervals` for
  sparse or local pair rates from 32 people up. Each source and
  recipient share at most one interval at risk. Its length gives
  the exposure and the same rate can contribute at acquisition. This
  requires distinct dates, no scheduled rate changes and either fixed
  follow-up or an entirely susceptible roster at entry.
- For static dense `Float64` matrices, `:auto` tries blocks at 256 people
  or more and at least one event per four people. A zero diagonal
  permits the block calculation.
- Try `backend=:events` for incremental pressure updates, `:blocks` for
  blocks or `:table` for the general calculation. Inspect `prepared.backends`
  to see which calculation ran. Ineligible terms and unsafe arithmetic
  can trigger a fallback.
- `blocksize=192` and `maxbytes=64*1024^2` are the defaults. The budget
  concerns extra dense layouts and block buffers. It does not limit the
  size of your data, all caches, saved histories or the Julia process.
  Measure construction and repeated scoring separately on your hardware.

## Which pairs can a date update skip?

Suppose A can first be infectious on day 6 and B acquired infection
by day 4. A contributes neither waiting time nor transmission pressure
at B's acquisition, however the dates move within those bounds.
Now suppose A was infectious from day 2 to day 3 and B acquired infection
on day 4. A cannot be B's source, but **one day of exposure** still
counts toward B's waiting time.

With complete [`CaseReports`](@ref), a [`CaseTimeSweep`](@ref) can use
the fixed bounds to skip pairs that cannot contribute. On a
dense roster of 128 to 1,024 people, it can keep a list per recipient
and share those lists with a following [`RateAllocation`](@ref) pass.
The lists refer to the full windows. Each move still checks the current
dates, including whether a candidate is infectious at the acquisition.
A person with no acquisition by the end of follow-up still contributes
time at risk.

Sparse rates and user-supplied candidate lists keep their own ordering.
For a broad set of windows the sweep falls back to scanning the roster.
No cutoff on distance, rate or posterior probability is involved.

## Reuse an expensive covariate

Suppose a contribution depends on a fixed location and an uncertain
distance scale. A **cache** keeps results of previous calculations
for reuse. Make its dependencies explicit.

```@example speed
function distance_weight(p, pop, i, j, states, period)
    distance = abs(pop.risks.x[i] - pop.risks.x[j])
    exp(-distance / p.range)
end
weight = LocalRate(distance_weight; parameters=(:range,), states=false,
                   period=false, cache=4096)
spatial = Population(DataFrame(x=[1.0, 3.0, 4.0, 10.0]))
contact = SourceRates(0.1, RateFormula(:beta) * weight)
location_model = ILM(spatial, SIR(contact, 0.5); initial=m.initial, window=m.window)
given_range = (range=2.0, beta=0.2)
location_study = InferenceProblem(location_model; parameters=given_range)
direct = loglikelihood(location_study, EpidemicState(h))
cached = prepare_rates(location_model, h, given_range)
@assert direct ≈ cached(given_range)
direct
```

An individual `LocalRate` can read its own state. A pair `LocalRate`
can read the two endpoints' states. For a rate depending on how many
*other* people are currently ill, use a plain callback. With explicit
declarations the callback receives only the listed parameters and
`nothing` for disabled arguments. Use `parameters=()` for fixed inputs.
Keep the population and captured data unchanged.

The capacity here is 4,096 values per rate, per chain. A new simulation,
rate preparation or call to `iterate!` starts fresh caches. A
frequently changing range, a cheap calculation or too little capacity
may leave little to reuse. For a tight loop over pairs, consider
capturing a fixed vector such as `x = spatial.risks[!, :x]` once.
Check the result against a fresh score before measuring time saved.

### Repeated distances

On a regular grid many pairs are the same distance apart. If only
distance and range matter, give `LocalRate` the matrix once. Row `j`
is the source and column `i` the recipient.

```@example speed
x = spatial.risks.x
distances = [abs(a - b) for a in x, b in x]
by_distance = LocalRate((p, d) -> exp(-d / p.range), distances; parameters=:range)
grid_contact = SourceRates(0.1, RateFormula(:beta) * by_distance)
grid_model = ILM(spatial, SIR(grid_contact, 0.5); initial=m.initial, window=m.window)
grid_rates = prepare_rates(grid_model, h, given_range)
@assert grid_rates(given_range) ≈ direct
grid_rates(given_range)
```

The matrix version takes a snapshot. Each chain stores a weight for
each distinct value, computed on first use. A new range invalidates the
weights. A change to `beta` leaves them valid because the callback sees
only `range` and one distance. This saves work when many pairs can share
a weight. It costs one index per pair. For sparse contacts or nearly
unique distances, the ordinary callback can use less memory.

When a `RateAllocation` move tries several values of a distance parameter
on the same dates, it can add up the time at risk at each distance once.
The next proposal only needs new weights and the sources present at each
acquisition. Each change of dates rebuilds these sums. This optimization
uses up to 8 MiB of extra array storage per prepared move per chain, in
addition to the pair table for date updates. Larger tables fall back to
summing each pair's contribution directly.

## Verify a changed history

Each saved draw has five log contributions in `draw.components` for
the epidemic, assigned sources, observations, sequences and priors.
Their sum gives the log posterior up to a constant. A proposal's
probability enters the acceptance calculation separately. Call
`logtarget(fit, draw.state; components=true)` for an independent check
of both the sum and its parts.

A chain checks its full history in a fresh workspace at initialization.
Local updates to hidden paths repeat the check every 256 sweeps to limit
rounding error. A fixed history needs no periodic reset because parameter
updates compute absolute scores.

For at least 128 people and 64 jumps, these checks can build a fresh
event table for numerical inputs and formulas made from arrays and numbers.
The initial check evaluates callbacks directly. Periodic checks can also
use a fresh table for local rates with declared inputs. Neither check
reuses a proposal's cache. `logtarget` always uses the direct calculation.

For local rates, a proposed path is compared with the accepted path over
the union of their event times. A change in one person's infectious period
affects everyone exposed to them, even if that person caused no recorded
infection. Between edits, a jump shared by both paths updates the difference
in pair contributions. Changes of rate period refresh the affected hazards.
For first-event conditioning, interior edits can reuse the initial total rate
when the first and last times stay fixed. Changing either endpoint or
editing a history with column-ordered ties triggers a fresh calculation.
Source probabilities and genealogies are checked separately. A long edit
can cost more than replaying the proposed history from the start.

For many retained sweeps the largest object may be the collection of
draws. [Record just the answers you need](estimation.md) if later
questions will not require the individual histories and parameters.

## Keep the runs reproducible

A **random number generator** (RNG) supplies the stream of random
values used in simulation and inference. A seed initializes the stream.
Use separate seeds for generating data and fitting the model. To compare
methods on the same data, keep the actual records alongside the seeds.

- `simulate!`, `observe`, `start!` and `iterate!` accept an RNG as
  the first argument. The generator controls event times, reports,
  simulated sequences, proposals and accept or reject decisions.
- For both one-pass and fixed-window fits, `start!(rng, fit, 4)` seeds
  a private stream for each chain. Both `iterate!(fit, n, plan)` and
  `question_draws!(fit, n, plan)` continue those streams.
- With one local chain, supplying an RNG to either call overrides the
  chain's private stream, even with `threaded=true`. Keep that generator
  and pass it again for continuation. Multiple chains and distributed
  runs use the streams stored with the chains.
- Start Julia with `julia --threads=4` to run four independent chains on
  four threads. Use `infer(rng, problem, plan; chains=4, threaded=true)`
  and continue with `iterate!(fit, n, plan; threaded=true)`. Threading
  parallelizes independent chains or temperature ladders. For a separate
  [pilot comparison](choosing.md), request `pilot=(threaded=true,)`
  in `recommend` or `threaded=true` in `tune_sampler` to run candidate
  schedules concurrently. A temperature pilot can separately request
  worker processes with `distributed=true`.
  Each active chain has its own workspace, stream and rate cache. The
  chains share study data. Keep these inputs read-only and make
  callbacks thread-safe. Use the supplied RNG in custom moves.
  Move timings are per chain, so their sum can exceed elapsed time.
- To use worker processes, leave `threaded=false`, set `distributed=true`
  and load Pathogen and any callbacks on the workers. Give each
  concurrent evaluation its own `LikelihoodWorkspace`. Include the memory
  used by each worker's copy of the population.

Use [StableRNGs.jl](https://github.com/JuliaRandom/StableRNGs.jl) for
repeatable input streams. Julia and package versions can change how many
values an algorithm draws. A stable sequence of random numbers alone
cannot guarantee identical fits. Compare scores on common histories
and check statistical agreement with uncertainty on fresh draws.

### Check computing cost

Run `julia --project=. benchmark/likelihood.jl 40 80 160` from the
repository root for likelihood timings and allocations in a fixed-window
SIR study. Compilation and setup are excluded. Include those
costs when planning a complete analysis.
