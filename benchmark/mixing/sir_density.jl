isdefined(@__MODULE__, :sir_fixture) || include("fixtures.jl")

import LogDensityProblems
using SparseArrays: nonzeros, nzrange, rowvals

struct SIRRiskDensity{P<:Union{Nothing,Exponential}, K<:Uniform, R<:Uniform}
    sparks_prior::P
    decay_prior::K
    removal_prior::R
    sparks_active::Bool
    has_events::Bool
    network_supported::Bool
    initial_susceptible::Int
    initial_removal_risk::Float64
    initial_log_distances::Vector{Float64}
    susceptible_time::Float64
    infectious_risk_time::Float64
    transmission_intervals::Vector{Tuple{Float64,Float64}}
    external_infections::Int
    selected_log_distance::Float64
    removals::Int
    removal_log_risk::Float64
end

function _sir_log_distance(distances, source, recipient)
    distance = distances[source, recipient]
    distance isa Real && 0 < Float64(distance) < Inf ||
        throw(ArgumentError("SIR distances between infectious and susceptible individuals must be positive and finite"))
    return log(Float64(distance))
end

function _sir_history_bounds(states, infection, removal)
    first_time, last_time = Inf, -Inf
    for i in eachindex(states)
        infected, removed = infection[i], removal[i]
        state = states[i]
        valid = if state == State_S
            (isnan(infected) && isnan(removed)) ||
                (isfinite(infected) && (isnan(removed) || (isfinite(removed) && !isless(removed, infected))))
        elseif state == State_I
            infected == -Inf && (isnan(removed) || isfinite(removed))
        elseif state == State_R
            infected == removed == -Inf
        else
            false
        end
        valid || throw(ArgumentError("Invalid SIR event history for individual $i"))
        for time in (infected, removed)
            if isfinite(time)
                first_time = min(first_time, time)
                last_time = max(last_time, time)
            end
        end
    end
    return first_time, last_time
end

function _sir_selected_weights(network, states, infection, removal, distances, sparks_active)
    external_infections = 0
    selected_log_distance = 0.0
    for recipient in eachindex(states)
        source = 0
        incoming = Int(network.external[recipient])
        for k in nzrange(network.internal, recipient)
            if nonzeros(network.internal)[k]
                source = rowvals(network.internal)[k]
                incoming += 1
            end
        end
        time = infection[recipient]
        if !isfinite(time)
            # Pathogen encodes people infected before follow-up as external roots.
            expected_external = states[recipient] != State_S
            if incoming != Int(expected_external) || network.external[recipient] != expected_external
                return false, 0, 0.0
            end
        elseif incoming != 1
            return false, 0, 0.0
        elseif source == 0
            sparks_active || return false, 0, 0.0
            external_infections += 1
        else
            # Pathogen's stable replay orders tied infections by individual ID,
            # then handles any removals at that time.
            source_infected = infection[source]
            source_removed = removal[source]
            previously_infected = isless(source_infected, time) ||
                                  (isequal(source_infected, time) && source < recipient)
            still_infectious = isnan(source_removed) || !isless(source_removed, time)
            previously_infected && still_infectious || return false, 0, 0.0
            selected_log_distance += _sir_log_distance(distances, source, recipient)
        end
    end
    return true, external_infections, selected_log_distance
end

function _sir_risk_priors(priors, sparks_active)
    all(group -> group !== nothing, (priors.sparks, priors.susceptibility, priors.infectivity,
                                    priors.transmissibility, priors.removal)) ||
        throw(ArgumentError("Expected explicit vectors for the SIR risk prior groups"))
    count_sparks = length(priors.sparks)
    count_sparks in (0, 1) && (!sparks_active || count_sparks == 1) &&
        isempty(priors.susceptibility) && isempty(priors.transmissibility) &&
        length(priors.infectivity) == length(priors.removal) == 1 ||
        throw(ArgumentError("Unsupported SIR risk parameter groups"))
    sparks = count_sparks == 0 ? nothing : only(priors.sparks)
    decay, removal = only(priors.infectivity), only(priors.removal)
    (sparks === nothing || (sparks isa Exponential && 0 < mean(sparks) < Inf)) &&
        decay isa Uniform && -Inf < minimum(decay) < maximum(decay) < Inf &&
        removal isa Uniform && 0 <= minimum(removal) < maximum(removal) < Inf ||
        throw(ArgumentError("Expected an exponential sparks prior and bounded uniform decay and removal priors"))
    return sparks, decay, removal
end

"""
    SIRRiskDensity(mcmc, events, network; condition_on_network)

Build the natural-scale conditional risk density for the SIR notebook fixtures.
The `RiskParameters` coordinate order is `(ε, κ, γ)` when the sparks prior is present,
including when ε is prior-only, or `(κ, γ)` when it is absent. The supported rates
are constant external sparks (or zero), unit susceptibility and transmissibility,
`distance^(-κ)` infection, and `γ * riskfactor1` removal. Priors are exponential
for sparks and bounded uniform for decay and removal. The evaluator requires
`condition_on_network=true` and no transmission network prior. It captures the
supplied history and parents, so rebuild it after either changes.
"""
function SIRRiskDensity(mcmc::MCMC, events::Events, network::TransmissionNetwork;
                        condition_on_network::Bool)
    mcmc isa MCMC{SIR} && events isa Events{SIR} ||
        throw(ArgumentError("This conditional evaluator requires an SIR model and history"))
    condition_on_network && mcmc.transmission_network_prior === nothing ||
        throw(ArgumentError("This SIR evaluator requires a retained network and no network prior"))
    rf = mcmc.risk_functions
    sparks_active = rf.sparks === _sir_sparks
    (sparks_active || rf.sparks === _sir_no_sparks) &&
        rf.susceptibility === _sir_one && rf.infectivity === _sir_distance &&
        rf.transmissibility === _sir_one && rf.removal === _sir_removal ||
        throw(ArgumentError("This SIR evaluator requires the notebook risk functions"))
    priors = _sir_risk_priors(mcmc.risk_priors, sparks_active)
    return _sir_risk_density(mcmc.population, mcmc.starting_states, events, network,
                             sparks_active, priors)
end

function _sir_risk_density(population, states, events, network, sparks_active, priors)
    n = Pathogen.individuals(population)
    infection, removal = events.infection, events.removal
    length(states) == length(infection) == length(removal) == length(network.external) == n &&
        size(network.internal) == (n, n) ||
        throw(DimensionMismatch("SIR population, states, events and network must have equal lengths"))
    distances = population.distances
    distances isa AbstractMatrix && size(distances) == (n, n) ||
        throw(DimensionMismatch("SIR distances must be a square population matrix"))
    removal_risk = population.risks[!, :riskfactor1]
    all(risk -> risk isa Real && 0 <= risk && Float64(risk) < Inf, removal_risk) ||
        throw(ArgumentError("SIR removal risk factors must be nonnegative and finite"))
    first_time, last_time = _sir_history_bounds(states, infection, removal)
    has_events = isfinite(first_time)
    network_supported, external_infections, selected_log_distance =
        _sir_selected_weights(network, states, infection, removal, distances, sparks_active)

    initial_susceptible = 0
    initial_removal_risk = 0.0
    initial_log_distances = Float64[]
    susceptible_time = 0.0
    infectious_risk_time = 0.0
    transmission_intervals = Tuple{Float64,Float64}[]
    removals = 0
    removal_log_risk = 0.0
    if has_events
        isfinite(last_time - first_time) || throw(ArgumentError("SIR follow-up duration must be finite"))
        initial_susceptible = count(==(State_S), states)
        infectious = findall(i -> !isnan(infection[i]) && states[i] != State_R, eachindex(states))
        sizehint!(initial_log_distances, initial_susceptible * count(==(State_I), states))
        # Only the person infected first can contribute pressure to the other.
        max_pairs = min(initial_susceptible * length(infectious), n * (n - 1) ÷ 2)
        sizehint!(transmission_intervals, max_pairs)
        # Integrate each rate only over the intersection of its active time and
        # [first_time, last_time]. In particular, there is no follow-up tail.
        infectious_start = map(time -> max(first_time, time), infection)
        infectious_end = map(time -> isnan(time) ? last_time : time, removal)
        for i in eachindex(states)
            risk = Float64(removal_risk[i])
            if states[i] == State_I
                initial_removal_risk += risk
            elseif states[i] == State_S
                susceptible_end = isnan(infection[i]) ? last_time : infection[i]
                susceptible_time += susceptible_end - first_time
                for source in infectious
                    source == i && continue
                    duration = min(susceptible_end, infectious_end[source]) - infectious_start[source]
                    initially_infectious = states[source] == State_I
                    if duration > 0 || initially_infectious
                        log_distance = _sir_log_distance(distances, source, i)
                        duration > 0 && push!(transmission_intervals, (log_distance, duration))
                        initially_infectious && push!(initial_log_distances, log_distance)
                    end
                end
            end
            if !isnan(infection[i]) && states[i] != State_R
                infectious_risk_time += risk * (infectious_end[i] - infectious_start[i])
            end
            if isfinite(removal[i])
                removals += 1
                removal_log_risk += log(risk)
            end
        end
    end
    return SIRRiskDensity(priors..., sparks_active, has_events, network_supported,
                          initial_susceptible, initial_removal_risk, initial_log_distances,
                          susceptible_time, infectious_risk_time, transmission_intervals,
                          external_infections, selected_log_distance, removals, removal_log_risk)
end

LogDensityProblems.capabilities(::Type{<:SIRRiskDensity}) = LogDensityProblems.LogDensityOrder{1}()
LogDensityProblems.dimension(target::SIRRiskDensity) = target.sparks_prior === nothing ? 2 : 3

function _sir_evaluate(target::SIRRiskDensity, x::AbstractVector, ::Val{gradient}) where {gradient}
    length(x) == LogDensityProblems.dimension(target) ||
        throw(DimensionMismatch("Wrong number of SIR risk parameters"))
    decay, removal = x[end - 1], x[end]
    no_density = (oftype(float(decay), -Inf), nothing)
    target.network_supported && all(isfinite, x) || return no_density
    sparks = target.sparks_active ? first(x) : zero(decay)
    value = logpdf(target.decay_prior, decay) + logpdf(target.removal_prior, removal)
    if target.sparks_prior !== nothing
        value += logpdf(target.sparks_prior, first(x))
    end
    isfinite(value) || return no_density

    # For an infection, log(event rate) and the source distribution's
    # -log(sum of source rates) cancel. The selected parent rate remains.
    value -= decay * target.selected_log_distance + removal * target.infectious_risk_time
    decay_gradient = -target.selected_log_distance
    removal_gradient = -target.infectious_risk_time
    sparks_gradient = zero(decay)
    if target.sparks_active
        value -= sparks * target.susceptible_time
        sparks_gradient -= target.susceptible_time
    end
    if target.external_infections > 0
        sparks > 0 || return no_density
        value += target.external_infections * log(sparks)
        gradient && (sparks_gradient += target.external_infections / sparks)
    end
    if target.removals > 0
        removal > 0 || return no_density
        value += target.removals * log(removal) + target.removal_log_risk
        gradient && (removal_gradient += target.removals / removal)
    end
    pressure = zero(decay)
    pressure_gradient = zero(decay)
    for (log_distance, duration) in target.transmission_intervals
        integrated_rate = duration * exp(-decay * log_distance)
        pressure += integrated_rate
        gradient && (pressure_gradient += integrated_rate * log_distance)
    end
    value -= pressure
    decay_gradient += pressure_gradient

    # Pathogen scores the first event conditional on its occurrence. Its
    # denominator contains every competing event in the initial state.
    if target.has_events
        total = sparks * target.initial_susceptible + removal * target.initial_removal_risk
        initial_gradient = zero(decay)
        for log_distance in target.initial_log_distances
            rate = exp(-decay * log_distance)
            total += rate
            gradient && (initial_gradient += rate * log_distance)
        end
        total > 0 && isfinite(total) || return no_density
        value -= log(total)
        if gradient
            decay_gradient += initial_gradient / total
            removal_gradient -= target.initial_removal_risk / total
            target.sparks_active && (sparks_gradient -= target.initial_susceptible / total)
        end
    end
    isfinite(value) || return no_density
    gradient || return value, nothing
    if target.sparks_prior === nothing
        return value, (decay_gradient, removal_gradient)
    end
    sparks_gradient -= inv(mean(target.sparks_prior))
    return value, (sparks_gradient, decay_gradient, removal_gradient)
end

LogDensityProblems.logdensity(target::SIRRiskDensity, x::AbstractVector) =
    first(_sir_evaluate(target, x, Val(false)))

function LogDensityProblems.logdensity_and_gradient(target::SIRRiskDensity, x::AbstractVector)
    value, gradient = _sir_evaluate(target, x, Val(true))
    return value, gradient === nothing ? zeros(length(x)) : collect(gradient)
end
