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
only checks the interface.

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
