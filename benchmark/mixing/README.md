# Mixing checks and paired sampler comparisons

Use Julia 1.11 or later for this optional environment. The package keeps its
existing Julia minimum. From the repository root, run the following commands.
Choose empty output directories outside the checkout.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GKSwstype=100
julia --project=benchmark/mixing -e 'using Pkg; Pkg.instantiate(); using Pathogen; @show pathof(Pathogen)'
julia --project=benchmark/mixing test/optional.jl
julia --project=benchmark/mixing examples/sampler_swaps.jl --smoke /tmp/pathogen-demo
julia --project=benchmark/mixing examples/sampler_swaps.jl --smoke --phylo /tmp/pathogen-phylo-demo
julia --project=benchmark/mixing benchmark/mixing/compare.jl /tmp/pathogen-check --smoke
```

The [example](../../examples/sampler_swaps.jl) switches one block between
transformed random-walk Metropolis and stepping-out slice sampling. It changes
the TN-ILM risk block by default or the PhyloILM substitution block with
`--phylo`. All other updates stay fixed within each comparison. The
example attempts 100 parent and child reversals per TN sweep and 80 per
PhyloILM sweep. Set the TN count to zero to examine a pair whose ordering
was slow to change with linked groups alone. The example writes
one diagnostic table, one table of block counters and a trace per fit, then
resumes each chain. Omit `--smoke` for longer runs. A successful smoke run
only checks the interface. See the [measured comparisons](results.md) for
longer runs, limitations and the choice of history checks.

## What each driver owns

* `iterate!(rng, fit, n, sampler; adapt_until=b)` appends exactly `n` sweeps.
  Use the **same cumulative** cutoff `b` when continuing. The legacy
  `iterate!(rng, fit, n, σ)` uses the same sweep. It retains the joint
  PhyloILM risk and substitution proposal, unless `split_parameters=true`.
* `sample_epidemic(rng, fit, sampler, n; warmup=b, keep_warmup=true)`
  uses AbstractMCMC for `b` additional warmup transitions followed by `n`
  production transitions on copies of initialized chains. It returns a
  `SamplingOutput`. Pass `sample_epidemic(out, n)` to obtain only new draws,
  leaving `out` intact. Continuation state contains the chain, private
  workspace, adaptation and RNG. Keeping that state uses memory proportional
  to the number of completed sweeps, including warmup. Treat callbacks and
  custom scalars as read-only. The default ensemble runs chains serially.
* Pathogen maintains admissible histories, observation bounds, source
  probabilities, epidemic and sequence scores and their caches. The
  `EpidemicSampler` settings choose the four updates. A new continuous kernel
  can subtype `AbstractParameterUpdate` and implement `parameter_step`.
  Its `ParameterTarget` includes the prior in natural coordinates. A method
  using a different coordinate system must include its Jacobian exactly once
  and return natural-scale values. Keep tuning state between calls and
  refresh all conditional scores or gradients whenever the block runs.
  See [the interface experiment](design.md) for the choice of dependencies.

Load MCMCDiagnosticTools for `diagnostics`, AbstractMCMC for the sampling
driver and SliceSampling for `SliceUpdate`. The slice extension also requires
AbstractMCMC and LogDensityProblems, which the example imports explicitly.
A typical PhyloILM setup with independent continuous decisions is

```julia
using Pathogen
import AbstractMCMC, SliceSampling, LogDensityProblems
sampler = EpidemicSampler(risk_parameters=TransformedMH(),
    substitution_parameters=SliceUpdate(0.25),
    event_times=BatchedEventMoves(0.5; batch_size=5),
    transmission_network=ParentMove())
```

### Trying a user-defined continuous update

For a minimal example, pick one natural-scale coordinate uniformly and
propose a symmetric Gaussian step. Both the selection probability and the
Gaussian proposal density cancel in the reverse direction. Reject a step
outside the support. Clipping it to a boundary would change the proposal.

```julia
using Pathogen, Random
struct CoordinateMH{N} <: AbstractParameterUpdate
    scales::NTuple{N, Float64}
end

function Pathogen.parameter_step(rng::AbstractRNG, update::CoordinateMH,
                                 target::ParameterTarget, current, state;
                                 covariance, iteration, adapt_until)
    length(current) == length(update.scales) || error("Use one scale per coordinate")
    all(s -> isfinite(s) && s > 0, update.scales) || error("Invalid step size")
    k = rand(rng, eachindex(current))
    x = copy(current)
    x[k] += update.scales[k] * randn(rng)
    old, new = target(current), target(x)
    isfinite(old) || error("The current conditional score must be finite")
    accept = isfinite(new) && log(rand(rng)) <= new - old
    return (parameters=accept ? x : current, state=nothing, accepted=accept,
            info=(coordinate=k, support_failure=!isfinite(new)))
end

# Example scales for the three TN notebook risk parameters.
sampler = EpidemicSampler(risk_parameters=CoordinateMH((0.0001, 0.1, 0.01)),
                          event_times=SIRTimeGibbs(link_rate=1.0))
```

This method uses fixed scales and no internal state. The same method works
for a JC69 substitution block with `CoordinateMH((0.03,))`. Pass the desired
configuration to `iterate!` or `sample_epidemic`. Pathogen supplies a fresh
target and records actual changes and the method's `info` on each sweep.

## Reading diagnostics

`diagnostic_draws` extracts scalar values from existing chains or the new
output. `diagnostic_values` accepts the same quantities on one saved draw.
Use `event_ids` for individual dates, `parents=((i,j),(0,j))` for a particular
source and the outside-source indicator, and `custom=(name=d -> ...,)` for
a scalar function of a draw. The user must flag any `prior_only` parameters.
Nonfinite dates give missing selected times. The mean and span use finite
infection times of cases acquired during follow-up. Mean durations require
both finite endpoints. A `-Inf` acquisition marks an initial case, with
its source excluded from the outside count.

With `graph=true`, each realized network contributes a largest weak component
and maximum outdegree. These are counts of people in the full population.
The component calculation includes acquired isolates, excludes never-infected
people and keeps separate outside introductions distinct. A person's ID is
the row index of that source and the column index of that recipient.
Compute statistics on draws before averaging. A union of sampled edges can
create paths or cycles absent from every draw. See the [sparse network
comparison](../graphs/README.md).

The table preserves chain order. For each quantity, MCMCDiagnosticTools
receives a draw × chain matrix and returns rank-normalized split R-hat,
bulk ESS, tail ESS and MCSE of the mean. Every retained sweep is supplied.
The initialization row is excluded and `burnin=b` drops exactly `b`
completed sweeps, so the first retained Julia row is `b+2`. The older notebook
`summary` uses row `b+1` and thinning. A sampling output drops flagged warmup
by default. `diagnostic_trace` plots warmup if saved and thins for display only.

A single chain gets ESS and MCSE but no R-hat. Fewer than ten draws per
chain, unequal lengths, missing values and constants get explicit statuses
and no convergence estimates. Descriptive summaries pool finite draws.
`disagreeing_constants` means distinct chains froze at distinct values.
Ties can leave one tail ESS undefined. Inspect `unchanged_chains` and
`change_fraction` across adjacent retained values, particularly for binary
indicators. A near-one R-hat is useful evidence only alongside adequate
bulk and tail precision, MCSE relative to the question, and the traces.
Treat ESS per second as unreliable when chains disagree.

`sampler_statistics` distinguishes Metropolis decisions, direct draws, actual
changes, failures of support, changed recipients and changed internal edges.
Event fractions compare each retained sweep to its predecessor, including
the first transition into production. A batch can change many dates. A
whole-network redraw can leave a particular edge fixed. Coupled parent
updates share the time-block decision. `diagnostic_movement` recovers
movement from old draws when counters are missing.

## Reproduce comparisons

```sh
julia --project=benchmark/mixing benchmark/mixing/compare.jl /tmp/pathogen-comparison
```

This runs the following three experiments. To choose a subset, append the
desired names, for example `fixed risk`. Each uses four chains with 10,000
sweeps and a 2,000-sweep warmup. Initialization for full fits uses 5,000
candidate histories per chain. The first stream continues after simulating
the common data with seed 11235. The others start at 11236–11238. Input and
starting state fingerprints must agree across paired variants.

| Experiment | What varies |
| --- | --- |
| `events` | Five or twenty truncated-normal batches, single-date SIR draws, linked groups, and an optional common shift |
| `fixed` | Four risk kernels on the same simulated SIR history and parents, checked against numerical integration of the full replay likelihood |
| `risk` | The same four kernels inside full TN-ILM sweeps, plus ordinary Pathogen Metropolis as a reference |

For the additional history and metric checks, pass one or more of the
following names. The PhyloILM fits use 5,000 sweeps, including 1,000 warmup
sweeps. All synthetic joint fits start with 5,000 initialization attempts.

| Experiment | What varies |
| --- | --- |
| `pairs` | A linked update alone or with a date exchange at rate thresholds 0.1, 1 and 2 |
| `stress` | Five batches, linked updates and exchanges at 1 with deliberately early and late starts |
| `reversal` | A hundred joint reversals with and without a marginal date exchange in TN-ILM |
| `metric` | NUTS with diagonal or unit metric, slice sampling and ordinary Metropolis in full TN-ILM sweeps |
| `combined` | Early and late starts, linked dates and 100 joint reversals. Compare ordinary, raw and transformed Metropolis, slice, and diagonal NUTS targeting 90% acceptance |
| `phylo` | Batch size, splitting parameter decisions, restricted infection moves, repeated parent proposals and joint reversals |
| `ascertained` | One or four parent proposals with linked moves on a separate fully observed simulation |

Add `--figures` to a comparison to generate four-chain traces and per-person
checks after sampling. To regenerate figures alone, pass an existing suite
directory to `figures.jl`. It reads trusted local history files. A second
fixed-history run below changes the sampling seeds, keeps the same data and
four starting points, and adds the diagonal metric before running the
original methods in reverse order.

```sh
julia --project=benchmark/mixing benchmark/mixing/compare.jl /tmp/check-more pairs stress reversal metric combined phylo ascertained --figures
julia --project=benchmark/mixing benchmark/mixing/run.jl /tmp/check-rates tn 10000 5000 linked_rev100 group0.1_rev100 group10_rev100
julia --project=benchmark/mixing benchmark/mixing/figures.jl /tmp/pathogen-comparison/events
julia --project=benchmark/mixing benchmark/mixing/continuous.jl /tmp/fixed-repeat 42000 2000 12235 --diagonal
```

The four risk methods are raw and transformed adaptive Metropolis, random-order
coordinate slice and conditional NUTS. For the comparison they share one
[specialized evaluator](sir_density.jl) for the notebook's smooth SIR risk
functions, fixed event presence, retained parents and no additional network
prior. The [NUTS adapter](nuts.jl) uses analytic derivatives and a unit metric
by default. `nuts_diag` uses AdvancedHMC's windowed diagonal mass adaptation
and dual averaging during a finite warmup, then freezes both settings.
It refreshes the phase point after every change to the conditioning variables.
`nuts_diag90` increases the target acceptance from 0.8 to 0.9 during warmup.
The generic package kernels also work with ordinary user-supplied functions
that accept only Float64. Transformed Metropolis, slice and NUTS require
interior starting values. They use log distance from a one-sided bound or
scaled logits on a bounded interval, adding the inverse log Jacobian once.
All stored risk draws and summaries use the original units.

The [SIR date update](sir_times.md) needs fixed parents during the time block,
nonnegative finite rates and bounded reporting delays. Only use it when
the initial states agree with the `-Inf` event dates. It cannot be combined
with a network prior, marginalized parents or coupled parent proposals.
A linked group is chosen from the current parents and rates, independently
of the time gaps. The individual draws still update the gaps. In PhyloILM
a sequence-likelihood decision corrects each shuffled infection batch.
A common shift is available only for TN-ILM.

The individual runners also support other experiments. Each invocation
uses a fresh destination. The first integer is total sweeps per chain and
the second is initialization attempts.

```sh
julia --project=benchmark/mixing benchmark/mixing/run.jl /tmp/tn tn 10000 5000 b5 scale b20 shift marginal gibbs linked linked_shift group0.1 group10
julia --project=benchmark/mixing benchmark/mixing/run.jl /tmp/phylo phylo 5000 5000 b5 scale b20 split gibbs5 linked5 linked10 linked20
julia --project=benchmark/mixing benchmark/mixing/run.jl /tmp/control phylo_ascertained 5000 5000 linked5_parents4 linked5_parents4_exchange16
julia --project=benchmark/mixing benchmark/mixing/dispersed.jl /tmp/early-late tn 50000 50000 b5 linked linked_rev100
julia --project=benchmark/mixing benchmark/mixing/field_runs.jl /tmp/hag hagelloch 5000 2500 raw pilot pilot_fixed pilot_ridge transformed plain_log reference_distance
julia --project=benchmark/mixing benchmark/mixing/field_runs.jl /tmp/tomato tomato 800 1500 raw pilot transformed
julia --project=benchmark/mixing benchmark/mixing/summarize.jl /tmp/tn/diagnostics.csv /tmp/tn/{b5,b20,gibbs,linked}
julia --project=benchmark/mixing benchmark/mixing/costs.jl /tmp/tn/costs.csv /tmp/tn/{b5,b20,gibbs,linked}
julia --project=benchmark/mixing benchmark/mixing/plots.jl /tmp/tn/plots /tmp/tn/{b5,b20,gibbs,linked}
```

`b5` and `b20` use σ = 1. `scale` keeps five batches and uses σ = 0.25 for
TN-ILM or 0.15 for PhyloILM. `shift` and `marginal` modify `b20` separately.
`split` gives PhyloILM separate risk and substitution moves at twenty batches.
`gibbs` updates individual dates. `linked` adds groups with transmission
rate at least 1. `group0.1` and `group10` change that cutoff. `swap1` adds
one marginal date-exchange proposal to `linked`, with minimum transmission
rate 1 in both directions. It is specific to TN-ILM. Numeric suffixes
on the PhyloILM Gibbs configurations choose the number of infection batches.
For example, `window0.5` limits each infection displacement using an auxiliary
interval of width 0.5 and `window0.5x10` also uses ten sequence batches.
Use `_rev80` to attempt 80 joint parent and child reversals in the event
block. Both models can use these moves. They leave the mean time fixed.
The suffix `_parents4` uses four sequential single-parent proposals in place
of one, as in `window0.5_rev80_parents4`. To try reassigning several children
together at fixed times, append `_exchange16` after the parent count. For
example, `linked5_parents4_exchange16` makes 16 attempts after those four
proposals. Each decision uses the tree left by the preceding decision.
See the [exchange ratio](sir_times.md#reassigning-several-children-at-fixed-dates-in-phyloilm).

The [experimental JC69 guide](guided.md) also tries several dates and
sources for one person together. For example, `guide4x64_parents4` makes
four attempts with 64 candidates each, including the incumbent. The
remaining date, reversal and parent updates match
`window0.5_rev80_parents4`. A full sequence-likelihood check corrects
each proposed change. The `_path` option corrects the whole sequence
of proposals at its endpoint, using every local guide ratio. Use this
only on the specified simulated fixture.

```sh
julia --project=benchmark/mixing benchmark/mixing/guided.jl /tmp/guide 1000 5000 window0.5_rev80_parents4 guide4x64_parents4 guide8x128_parents4
julia --project=benchmark/mixing benchmark/mixing/guided.jl /tmp/guide-long 10000 5000 window0.5_rev80_parents4 guide8x128_path_parents4
julia --project=benchmark/mixing benchmark/mixing/figures.jl /tmp/guide
```

The optional `dispersed.jl` check starts the first two chains earlier and the
other two later. After ordinary initialization, move each finite infection
80%, 40%, 40% or 80% of the way to its current feasible endpoint, in seed
order. Change parents' times first when moving earlier, children's first
when moving later. Keep parents, removals, parameters and random streams
fixed. Charge this work and a full score refresh to initialization.

The original PhyloILM fit includes a prior-only sparks parameter and misses
some infections. The ascertained fixture omits that parameter and uses new,
independent observation delays within the fitted bounds. These are different
data. The [field pilots](field.md) use a 50% cutoff and separate paired starts.

## Timing and files

Each run writes `settings.toml`, `status.txt`, sparse `progress.log` entries
and `error.log` on failure. Each finished chain writes starting scalars,
a fingerprint, all sweep summaries, kernel counters, block totals, phase
timings and measured chunk durations. The preflight uses disposable state.
For SIR Gibbs updates, `events-SEED.csv` distinguishes sequence decisions on
infection batches from individual reversal decisions and the number kept
after any final sequence correction. Opposite reversals can cancel within
one sweep. When enabled, `network-SEED.csv` records exchange attempts,
eligible proposals, acceptances and the number of reassignments, counting
multiple changes to the same child separately. The network row's `changes`
counts its own changed proposals.
Its `changed_parents` and `changed_internal_edges` count net differences
between saved sweeps, including any reassignments in the time update.
Use the net changes in dates and parents to assess movement.
Initialization is measured once and charged equally to every paired full fit.
Production seconds sum the wall time of all four serial sampling loops,
including sweep storage and garbage collection. Data simulation, compilation
preflight, state copying, file export and table construction are outside that
clock. Total fit seconds add all initializations and warmups. Allocations
measure total bytes allocated, which can greatly exceed peak resident memory.
The clocks include any remaining compilation within these phases. A replay
count includes calls that refresh rates without returning a likelihood.

`equal_sweeps` uses the whole retained sample. `production_cap` also truncates
each method to its longest measured prefix within the smallest production
budget. `fit_cap` charges setup and warmup against the smallest fit budget.
All chains in a prefix stop at the same sweep. Actual seconds can fall short
of the cap by one chunk. If a budget cannot hold even one chunk for a
method the corresponding comparison is skipped. Conditional-only fits
exclude epidemic updates. Full fits include them. Keep all run directories
outside Git.

In every row, including `fit_cap`, `seconds`, `bulk_per_second` and
`tail_per_second` refer to production. For rates including initialization
and warmup use `total_seconds`, `bulk_per_total_second` and
`tail_per_total_second`. Equal-sweep rows use the outer production clock.
Time caps sum the measured chunks, which exclude a small amount of loop
overhead. The sweep numbers in exported files start at 1, so a warmup of
`b` ends just before CSV sweep `b+1`, corresponding to Julia row `b+2`.

## Look beyond the three selected dates

For the synthetic joint SIR runs the runner also saves retained, unthinned
dates and integer source IDs by person in `history-SEED.jls`. Use only files
from your own trusted Julia runs with the same Julia version. The following
command checks every person in each of the two fits. It keeps each run
separate.

```sh
julia --project=benchmark/mixing benchmark/mixing/history_summary.jl /tmp/people /tmp/pathogen-comparison/events/{b5,linked}
julia --project=benchmark/mixing benchmark/mixing/history_plot.jl /tmp/people /tmp/people/check.png b5 linked
julia --project=benchmark/mixing benchmark/mixing/pair_check.jl /tmp/people 22 83 /tmp/pathogen-comparison/events/{b5,linked}
```

The four event summaries are infection time, infection time minus that
draw's finite mean, removal time and duration. Read the counts of available
estimates alongside the maximum R-hat and the worst individual ID.
`parent_diagnostics.csv` compares each recipient's empirical distributions
of source identities using the largest pairwise total variation distance
between chains. This is half the sum of the absolute differences in source
frequencies. It equals zero for identical distributions and one for disjoint
distributions. Sampling noise matters, especially for rare sources and short
chains. A frozen assignment may be structurally required. See
`parent_modes.csv` for the most common source and available sample count for
each chain. Source 0 is external. Initial and absent infections are excluded.
`source_diagnostics.csv` checks each source that reached 5% frequency in
at least one chain, for recipients with a known source at every retained
sweep. It gives the within-chain probability range, R-hat, ESS and MCSE
for each binary indicator. Read the number of frozen chains as well as
the estimates. This exploratory screen can miss rare alternatives.
`history_movement.csv` separates infection and removal movement between
adjacent retained sweeps in each chain. It counts a date only when finite
at both ends of the comparison. The first production sweep has no retained
predecessor, so this table excludes the transition out of warmup.

`pair_check.jl` compares two people infected during follow-up. It reports
diagnostics for both dates, their gap, their order and the two directed
source indicators, including the same common time budgets as the main
quantities. The displayed frequencies use groups of 100 consecutive
retained sweeps. These are exploratory checks. The example IDs were selected
after inspecting the four-chain source distributions.

With `--figures`, `history_budgets.csv` also gives each person's infection
date diagnostics and the maximum source distance using the common production
and fit budgets. The same time cutoff applies to dates and parents. Compare
those rows with the equal-sweep tables before attributing an improvement
to a more expensive update.

For a separate profile of replay, graph statistics, tree construction and
substitution workspaces, run
`julia --project=benchmark/mixing benchmark/mixing/kernel_costs.jl /tmp/pathogen-kernels`.
Those measurements repeat an operation on one accepted state. A sequence
workspace is reusable only for a fixed tree topology and alignment length.

### Checking saved scores

For the three SIR fixtures, [verify_scores.jl](verify_scores.jl) rebuilds
the joint log posterior for up to 200 evenly spaced production draws per
chain, including the endpoints. Use trusted local benchmark output with
the corresponding Julia version. The script reads serialized histories.

```sh
julia --project=benchmark/mixing benchmark/mixing/verify_scores.jl /tmp/scores.csv /tmp/pathogen-check/events/b5 /tmp/pathogen-check/events/linked
```

The calculation checks observation windows and parent eligibility. It
integrates the hazard over each pair's overlap of infectious and susceptible
intervals, adds the selected jump rates, divides by the initial total
hazard and includes the natural-scale priors. For PhyloILM it builds a
fresh tree and calls the same sequence likelihood on that tree. This
checks the saved score against an independent epidemic calculation and a
fresh sequence evaluation. A score comparison alone cannot check the
transition probabilities of the sampler.

See [future extensions](future.md) for variable-length histories and
incomplete observation.
