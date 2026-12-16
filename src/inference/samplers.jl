abstract type AbstractEventUpdate end
abstract type AbstractNetworkUpdate end

"""
    ConditionalNetworkDraw(; condition_on_network=false)

TN-ILM redraw of all parents from the conditional distribution. By default
the risk and time updates marginalize parents. With `condition_on_network=true`
they instead retain the current parents and their log probabilities.
"""
struct ConditionalNetworkDraw <: AbstractNetworkUpdate
  condition_on_network::Bool
end
ConditionalNetworkDraw(; condition_on_network::Bool=false) =
  ConditionalNetworkDraw(condition_on_network)

"""
    ParentMove(; coupled=false, proposals=1, exchanges=0)

PhyloILM update of one parent at a time, with a sequence-likelihood correction.
Set `proposals` to repeat this step within a sweep. Each step independently
chooses a recipient, so a parent may change twice within a sweep.
Set `exchanges` to try reassigning two or more children together between
a parent and its own source. Each attempt draws a recipient uniformly
even when its source cannot participate. Eligible exchanges account for
all changed source probabilities and the full sequence likelihood.
With `coupled=true`, parents are proposed along with their acquisition
dates in the same batch. Leave `proposals=1, exchanges=0` for this mode.
"""
struct ParentMove <: AbstractNetworkUpdate
  coupled::Bool
  proposals::Int
  exchanges::Int
  function ParentMove(coupled::Bool, proposals::Integer=1, exchanges::Integer=0)
    proposals >= 1 || throw(ArgumentError("Use at least one parent proposal"))
    exchanges >= 0 || throw(ArgumentError("The number of exchanges must be nonnegative"))
    coupled && (proposals != 1 || exchanges != 0) &&
      throw(ArgumentError("Coupled parents are updated in event batches"))
    return new(coupled, Int(proposals), Int(exchanges))
  end
end
ParentMove(; coupled::Bool=false, proposals::Integer=1, exchanges::Integer=0) =
  ParentMove(coupled, proposals, exchanges)

"""
    EpidemicSampler(; risk_parameters=AdaptiveMH(), event_times=BatchedEventMoves(),
                    transmission_network=nothing, substitution_parameters=AdaptiveMH(),
                    joint_parameters=false)

Choose updates for the existing model. A TN-ILM ignores substitution
parameters. It defaults to `ConditionalNetworkDraw()` for batched times
and `ConditionalNetworkDraw(true)` for `SIRTimeGibbs`, which needs the
current parents to compute the conditional dates.
A PhyloILM uses `ParentMove()` and separate risk and substitution decisions.
Use `joint_parameters=true` with two `AdaptiveMH` updates for the legacy
PhyloILM joint proposal. Pass this configuration in place of the event
standard deviation in `iterate!`. Each chain owns its state and adaptation.
"""
struct EpidemicSampler{R <: AbstractParameterUpdate, E <: AbstractEventUpdate,
                       N <: Union{Nothing, AbstractNetworkUpdate}, P <: AbstractParameterUpdate}
  risk_parameters::R
  event_times::E
  transmission_network::N
  substitution_parameters::P
  joint_parameters::Bool
end

function EpidemicSampler(; risk_parameters=AdaptiveMH(), event_times=BatchedEventMoves(),
                         transmission_network=nothing, substitution_parameters=AdaptiveMH(),
                         joint_parameters::Bool=false)
  if joint_parameters && !(risk_parameters isa AdaptiveMH && substitution_parameters isa AdaptiveMH)
    throw(ArgumentError("The joint proposal requires two AdaptiveMH updates"))
  end
  return EpidemicSampler(risk_parameters, event_times, transmission_network,
                         substitution_parameters, joint_parameters)
end

"""
    sample_epidemic(rng, mcmc, sampler, n; warmup=0, keep_warmup=false,
                    adapt_cov=100, regularization=1e-6, progress=true,
                    ensemble=AbstractMCMC.MCMCSerial(), callback=nothing)
    sample_epidemic(output, n; progress=true, ensemble=..., callback=nothing)

Load AbstractMCMC.jl to run `n` production sweeps after `warmup` additional
sweeps on copies of chains prepared by `start!`. Each unseeded chain draws
one UInt64 seed from `rng`. Previously started distributed streams resume
from their saved state. The input and previously returned draws stay intact.

The result is an AbstractMCMC SamplingOutput with a row per saved sweep.
Each entry exposes the fields used by `diagnostic_values`, a cumulative
`sweep`, original `chain` ID, a `warmup` flag and its block `statistics`.
The optional callback receives `(rng, model, sampler, draw, state, i; kwargs...)`
on each save. Its RNG belongs to the driver for this call and is separate
from the proposal stream. Treat the remaining arguments as read-only.
The index `i` counts saves
within this call and the `chain_number` keyword preserves the original ID.
When chains start at different sweeps, read each draw's `sweep` instead of
the shared call-local `iterations` axis. The last state includes the full chain
and workspace. Resume it with the second form to return only new draws.

`keep_warmup=true` saves the additional rows for trace plots. Diagnostics
exclude those rows by default and `burnin` denotes an absolute completed
sweep cutoff. Adaptation stops after warmup, also when continuing a run.
"""
function sample_epidemic end
