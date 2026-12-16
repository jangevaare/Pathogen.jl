module PathogenAbstractMCMCExt

import AbstractMCMC as A
using Random: AbstractRNG, MersenneTwister
using Pathogen: Pathogen, MCMC, EpidemicSampler
import Pathogen: sample_epidemic, diagnostic_draws, diagnostic_trace, diagnostics, sampler_statistics

struct Model{M} <: A.AbstractModel
  fit::M
end
struct Sampler{S} <: A.AbstractSampler
  settings::S
  interval::Int
  regularization::Float64
end
struct State{C,W,I,S}
  chain::C
  work::W
  initial::I
  sampler::S
  until::Int
  id::Int
end

A.requires_unconstrained_space(::Sampler) = false

# Standard AbstractMCMC callbacks can request a flat parameter vector.
# Event histories stay in the draw, with natural-scale scalar summaries
# available through the same extractor as the legacy driver.
function A.getparams(state::State)
  mc = state.chain
  parameters = convert(Vector{Float64}, mc.risk_parameters[end])
  mc.substitution_model === nothing || append!(parameters, Pathogen._sm_vector(mc.substitution_model[end]))
  return parameters
end
function A.getstats(state::State)
  mc = state.chain
  stats = last(mc.statistics)
  return (log_posterior=last(mc.log_posterior), risk_changes=stats.risk.changes,
          changed_times=stats.changed_times, changed_parents=stats.changed_parents)
end

# AbstractMCMC reseeds its driver RNG for each chain. The actual sweep RNG
# travels with the saved state, including when a different worker resumes it.
function advance(state, warmup)
  mc, sampler = state.chain, state.sampler
  warmup == (mc.iterations < state.until) || error("Inconsistent warmup state")
  Pathogen._advance!(mc.chain_rng, mc, state.work, sampler.settings, state.initial,
                     sampler.interval, state.until, sampler.regularization)
  draw = Pathogen._diagnostic_saved_draw(mc, mc.iterations, state.id)
  return merge(draw, (; warmup, statistics=last(mc.statistics))), state
end

A.step(::AbstractRNG, ::Model, ::Sampler, state::State; kwargs...) = advance(state, false)
A.step_warmup(::AbstractRNG, ::Model, ::Sampler, state::State; kwargs...) = advance(state, true)

const Draw = NamedTuple{(:events, :network, :risk_parameters, :substitution_model,
                         :log_posterior, :sweep, :chain, :warmup, :statistics)}
const Output = A.SamplingOutput{<:Draw}

function sample_states(states, n, warmup, keep_warmup;
                       ensemble=A.MCMCSerial(), callback=nothing, progress=true)
  n > 0 || throw(ArgumentError("Request at least one production draw"))
  first_state = first(states)
  model = Model(first_state.work.model)
  function on_draw(rng, model, sampler, draw, state, i; kwargs...)
    # Logging or subsampling in a callback must not consume proposal draws.
    callback(rng, state.work.model, state.sampler.settings, draw, state, i;
             kwargs..., chain_number=state.id)
  end
  # The initial state is already a complete Pathogen draw. Even the first
  # AbstractMCMC transition must advance it by one completed sweep.
  out = A.sample(MersenneTwister(0), model, first_state.sampler, ensemble,
                 Int(n) + (keep_warmup ? warmup : 0), length(states);
                 initial_state=states, num_warmup=warmup,
                 discard_initial=keep_warmup ? 0 : warmup,
                 save_state=true, chain_type=A.SamplingOutput, progress,
                 callback=callback === nothing ? nothing : on_draw)
  # SamplingOutput has a single row axis. Restore cumulative labels when
  # possible. Uneven starts retain per-chain labels in each saved draw.
  start = out[1,1].sweep
  all(j -> out[1,j].sweep == start, 1:size(out,2)) || return out
  return A.SamplingOutput(out.samples; iterations=start:out[end,1].sweep,
                          sampling_stats=out.sampling_stats, sampler_states=out.sampler_states)
end

function sample_epidemic(rng::AbstractRNG, m::MCMC, sampler::EpidemicSampler, n::Integer;
                         warmup::Int=0, keep_warmup::Bool=false, adapt_cov::Int=100,
                         regularization::Real=1e-6, kwargs...)
  n > 0 || throw(ArgumentError("Request at least one production draw"))
  isempty(m.markov_chains) && throw(ArgumentError("Call start! before sample_epidemic"))
  warmup >= 0 && adapt_cov >= 0 || throw(ArgumentError("Negative warmup or adaptation interval"))
  isfinite(regularization) && regularization >= 0 ||
    throw(ArgumentError("regularization must be finite and nonnegative"))
  model = Pathogen._model_only(m)
  resolved = Pathogen._resolve_sampler(model, sampler)
  initial = Pathogen._initial_covariances(model, resolved)
  driver = Sampler(resolved, adapt_cov, Float64(regularization))
  states = map(enumerate(m.markov_chains)) do (id, original)
    mc = deepcopy(original)
    if mc.chain_rng === nothing
      mc.chain_rng = MersenneTwister(rand(rng, UInt64))
    end
    local_driver = deepcopy(driver)
    Pathogen._prepare_updates!(mc, local_driver.settings)
    # User functions can capture mutable scratch arrays. Even in a threaded
    # ensemble no other chain should use these while a score is evaluated.
    State(mc, Pathogen._sweep_work(deepcopy(model)), deepcopy(initial), local_driver, mc.iterations + warmup, id)
  end
  return sample_states(states, n, warmup, keep_warmup; kwargs...)
end

# A view that ends early still holds the state of the original run.
# Resuming it as though it ended at its last displayed row would skip draws.
function sample_epidemic(output::Output, n::Integer; kwargs...)
  check_output(output)
  for (j, state) in enumerate(output.sampler_states)
    state isa State || throw(ArgumentError("Missing continuation state"))
    output[end, j].sweep == state.chain.iterations ||
      throw(ArgumentError("Resume from the last saved sweep"))
  end
  ids = map(s -> s.id, output.sampler_states)
  allunique(ids) || throw(ArgumentError("Cannot resume duplicate chains"))
  return sample_states(deepcopy(output.sampler_states), n, 0, false; kwargs...)
end

function check_output(output)
  size(output,1) > 0 && size(output,2) > 0 || throw(ArgumentError("Empty sampling output"))
end
function selected(output, burnin, include_warmup)
  check_output(output)
  burnin >= 0 || throw(ArgumentError("burnin must be nonnegative"))
  return map(1:size(output,2)) do j
    keep = findall(d -> d.sweep > burnin && (include_warmup || !d.warmup),
                   view(output.samples, :, j))
    isempty(keep) && throw(ArgumentError("No draws left in chain $j"))
    keep
  end
end

function diagnostic_draws(output::Output; burnin::Integer=0, include_warmup::Bool=false,
                          event_ids=(), parents=(), custom::NamedTuple=NamedTuple(),
                          prior_only=(), graph::Bool=false)
  indices = selected(output, burnin, include_warmup)
  schema = Pathogen._diagnostic_schema(output[1,1]; event_ids, parents, custom, prior_only, graph)
  chains = [output[1,j].chain for j in eachindex(indices)]
  sweeps = [[output[i,j].sweep for i in indices[j]] for j in eachindex(indices)]
  values = map(eachindex(indices)) do j
    x = Matrix{Pathogen._DiagnosticScalar}(undef, length(indices[j]), length(schema.names))
    for (k, i) in enumerate(indices[j])
      Pathogen._diagnostic_values!(view(x,k,:), output[i,j], schema)
    end
    x
  end
  return (; names=schema.names, roles=schema.roles, chains, sweeps, values)
end
function diagnostics(output::Output; maxlag=nothing, autocov_method=nothing, kwargs...)
  draws = diagnostic_draws(output; kwargs...)
  autocov_method === nothing && return diagnostics(draws; maxlag)
  return diagnostics(draws; maxlag, autocov_method)
end
function diagnostic_trace(output::Output; quantities=nothing, thin=1, warmup=nothing, kwargs...)
  draws = diagnostic_draws(output; include_warmup=true, kwargs...)
  if warmup === nothing
    boundaries = [maximum(d -> d.warmup ? d.sweep : 0, column) for column in eachcol(output.samples)]
    all(==(first(boundaries)), boundaries) ||
      throw(ArgumentError("Warmup ends at different sweeps. Plot chains separately or pass warmup=0"))
    warmup = first(boundaries)
  end
  return diagnostic_trace(draws; quantities, thin, warmup)
end
function sampler_statistics(output::Output; burnin::Integer=0)
  indices = selected(output, burnin, false)
  rows = NamedTuple[]
  for (j, retained) in enumerate(indices)
    records = [output[i,j].statistics for i in retained]
    draw = output[1,j]
    Pathogen._block_rows!(rows, draw.chain, records, retained, draw.substitution_model !== nothing)
  end
  return Pathogen._block_table(rows)
end

end
