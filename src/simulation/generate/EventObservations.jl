# A discrete CDF can underflow even when the allowed atoms have finite
# log probabilities. In that rare case normalize those atoms directly.
function _forced_integer_delay(rng, delay, limit)
  days = ceil(Int, minimum(delay)):floor(Int, min(limit, maximum(delay)))
  mass = -Inf
  for day in days
    mass = _report_logadd(mass, logpdf(delay, day))
  end
  isfinite(mass) || throw(ArgumentError("forced report has no delay mass by removal"))
  target = mass - randexp(rng)
  cumulative = -Inf
  for day in days
    cumulative = _report_logadd(cumulative, logpdf(delay, day))
    cumulative >= target && return day
  end
  error("Inconsistent delay probabilities")
end

# Preserve the established seeded draws except when a tiny conditioning
# probability would be lost by a probability-scale sampler.
function _course_report_time(rng, delay, onset, stop)
  limit = stop - onset
  lower = 0.0
  if minimum(delay) >= 0
    # A discrete CDF includes a report exactly at removal. Conditioning
    # on zero mass can otherwise return a quantile with zero probability.
    if delay isa DiscreteUnivariateDistribution && eltype(delay) <: Integer &&
        cdf(delay, limit) < floatmin(Float64)
      return onset + _forced_integer_delay(rng, delay, limit)
    end
    mass = logcdf(delay, limit)
    isfinite(mass) || throw(ArgumentError("forced report has no delay mass by removal"))
    if delay isa ContinuousUnivariateDistribution && mass < log(floatmin(Float64))
      return _forced_report_time(rng, delay, onset, stop, mass)
    end
    if delay isa DiscreteUnivariateDistribution && applicable(truncated, delay, nothing, limit)
      # Avoid subtracting two log zeros in older Distributions versions.
      # A nonnegative delay needs no further lower bound.
      lower = nothing
    end
  end
  wait = rand(rng, truncated(delay, lower, limit))
  if delay isa DiscreteUnivariateDistribution
    0 <= wait <= limit && isfinite(logpdf(delay, wait)) ||
      throw(ArgumentError("forced report has no supported discrete delay by removal"))
  end
  return onset + wait
end

function generate(rng::AbstractRNG,
                  ::Type{EventObservations},
                  sim::Simulation{S, M},
                  delay_infection::UnivariateDistribution{D},
                  delay_removal::UnivariateDistribution{D};
                  seq_len::Union{Nothing, Int64}=nothing,
                  force::Bool = false) where {
                    S <: Union{SEIR, SIR},
                    M <: AbstractILM,
                    D <: Distributions.ValueSupport}
  infection = fill(NaN, individuals(sim.events))
  removal = fill(NaN, individuals(sim.events))
  if force
    for i in findall(sim.events.infection .!== NaN)
      if sim.events.infection[i] == -Inf
        infection[i] = -Inf
        if sim.events.removal[i] == -Inf
          removal[i] = -Inf
        else
          removal[i] = sim.events.removal[i] + rand(rng, delay_removal)
        end
      else
        if isnan(sim.events.removal[i])
          infection[i] = sim.events.infection[i] + rand(rng, delay_infection)
        elseif sim.events.removal[i] > -Inf
          infection[i] = _course_report_time(rng, delay_infection, sim.events.infection[i],
                                             sim.events.removal[i])
          removal[i] = sim.events.removal[i] + rand(rng, delay_removal)
        end
      end
      @debug "Infection observation of i = $i at t = $(round(infection[i], digits=3)) (actual infection onset at t = $(round(sim.events.infection[i], digits=3)))"
      @debug "Removal observation of i = $i at t = $(round(removal[i], digits=3)) (actual removal at t = $(round(sim.events.removal[i], digits=3)))"
    end
  else
    for i in findall(sim.events.infection .!== NaN)
      if sim.events.infection[i] == -Inf
        infection[i] = -Inf
        if sim.events.removal[i] == -Inf
          removal[i] = -Inf
        else
          removal[i] = sim.events.removal[i] + rand(rng, delay_removal)
        end
      else
        infection_delay = rand(rng, delay_infection)
        if sim.events.removal[i] === NaN
          infection[i] = sim.events.infection[i] + infection_delay
        else
          if infection_delay + sim.events.infection[i] < sim.events.removal[i]
            infection[i] = sim.events.infection[i] + infection_delay
            removal[i] = sim.events.removal[i] + rand(rng, delay_removal)
          end
        end
      end
      @debug "Infection observation of i = $i t = $(round(infection[i], digits=3)) (actual infection onset at t = $(round(sim.events.infection[i], digits=3)))"
      @debug "Removal observation of i = $i at t = $(round(removal[i], digits=3)) (actual removal at t = $(round(sim.events.removal[i], digits=3)))"
    end
  end
  if M == PhyloILM
    seq_len == nothing && error("Must specify a sequence length with $(M)s")
    tree, event_nodes = generate(Tree,
                                sim.events,
                                infection,
                                sim.transmission_network)
    seq_full = _simulate_sequences(rng, RNASeq, tree, sim.substitution_model, seq_len)
    seq_obs = Union{Nothing, RNASeq}[isnothing(event_nodes[i]) ? nothing : seq_full[event_nodes[i]] for i = eachindex(infection)]
    return EventObservations{S}(infection, removal, seq_obs)
  else
    return EventObservations{S}(M, infection, removal)
  end
end

function generate(rng::AbstractRNG,
                  ::Type{EventObservations},
                  sim::Simulation{S, M},
                  delay_infection::UnivariateDistribution{D};
                  seq_len::Union{Nothing, Int64}=nothing) where {
                    S <: Union{SEI, SI},
                    M <: AbstractILM,
                    D <: Distributions.ValueSupport}
  infection = fill(NaN, individuals(sim.events))
  @simd for i in findall(.!isnan.(sim.events.infection))
    if sim.events.infection[i] == -Inf
      infection[i] = -Inf
    else
      infection[i] = sim.events.infection[i] + rand(rng, delay_infection)
    end
    @debug "Infection observation of i = $i at t = $(round(infection[i], digits=3))) (actual infection onset at t = $(round(sim.events.infection[i], digits=3)))"
  end
  if M == PhyloILM
    seq_len == nothing && error("Must specify a sequence length with $(M)s")
    tree, event_nodes = generate(Tree,
                                sim.events,
                                infection,
                                sim.transmission_network)
    seq_full = _simulate_sequences(rng, RNASeq, tree, sim.substitution_model, seq_len)
    seq_obs = Union{Nothing, RNASeq}[isnothing(event_nodes[i]) ? nothing : seq_full[event_nodes[i]] for i = eachindex(infection)]
    return EventObservations{S}(infection, seq_obs)
  else
    return EventObservations{S}(M, infection)
  end
end

"""
    observe([rng,] sim::Simulation, onset_delay[, removal_delay]; kwargs...)

Generate compact [`EventObservations`](@ref) with the simulation's model
choice. For SIR and SEIR, `force=true` truncates onset delays at removal
when it occurs. A discrete delay can land exactly at removal. The
conditioning interval must have positive delay probability. Without
forcing, a report delayed until removal or later suppresses both reports.
Delays can extend beyond the simulation stop. Use `seq_len` for PhyloILM.
The resulting one-pass fit uses hard bounds.
For normalized reporting probabilities and surveillance windows, use
[`DelayedReports`](@ref) on a fixed-window simulation.
"""
observe(rng::AbstractRNG, x::Simulation{<:DiseaseStateSequence}, y::UnivariateDistribution, z::UnivariateDistribution; kwargs...) = generate(rng, EventObservations, x, y, z; kwargs...)
observe(rng::AbstractRNG, x::Simulation{<:DiseaseStateSequence}, y::UnivariateDistribution; kwargs...) = generate(rng, EventObservations, x, y; kwargs...)

observe(x::Simulation{<:DiseaseStateSequence}, y::UnivariateDistribution, z::UnivariateDistribution; kwargs...) = observe(_default_rng(), x,y,z; kwargs...)
observe(x::Simulation{<:DiseaseStateSequence}, y::UnivariateDistribution; kwargs...) = observe(_default_rng(), x, y; kwargs...)
generate(::Type{EventObservations}, args...; kwargs...) = generate(_default_rng(), EventObservations, args...; kwargs...)
