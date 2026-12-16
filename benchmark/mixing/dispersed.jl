# Same data, initialization budget and sampling streams as run.jl. Stress
# the history updates by starting two chains early and two late.
isdefined(@__MODULE__, :run_suite) || include("run.jl")

function disperse_infections!(m::MCMC{SIR}, fraction)
    -1 < fraction < 1 || throw(ArgumentError("Choose an interior fraction"))
    mc = only(m.markov_chains)
    length(mc) == 0 || error("Only move a fresh initialization")
    e, network, rp = copy(only(mc.events)), only(mc.transmission_network), only(mc.risk_parameters)
    ids = findall(isfinite, e.infection)
    # Moving toward earlier dates, change the parent first to make room for
    # its children. Reverse that traversal for a shift toward later dates.
    sort!(ids; by=i -> e.infection[i], rev=fraction > 0)
    for i in ids
        t = e.infection[i]
        lo, hi = Pathogen._bounds(i, State_I, m.event_extents, m.event_observations, e, network)
        lo <= t <= hi || error("Inconsistent starting infection time for individual $i")
        endpoint = fraction < 0 ? lo : hi
        x = t + abs(fraction) * (endpoint - t)
        lo < x < hi && (e.infection[i] = x)
    end

    # All saved scores refer to the new starting point. Rebuilding even
    # the parent probabilities matters when unrelated infections cross.
    ll, rates, ids = Pathogen.loglikelihood(rp, m.risk_functions, e, m.population, m.starting_states)
    terms = Pathogen._parent_terms(m, network, rates, ids)
    base, sequence = ll + Pathogen.logprior(rp, m.risk_priors), nothing
    if mc.substitution_model !== nothing
        sm = only(mc.substitution_model)
        sequence = Pathogen._sequence_score(m, e, network, sm, Pathogen._BlockStats())
        base += Pathogen.logprior(sm, m.substitution_model_prior) + sequence
    end
    isfinite(base + sum(terms)) || error("Shifted initialization outside joint support")
    mc.events[1] = e
    mc.log_posterior[1] = base + sum(terms)
    mc.network_logprobabilities = terms
    mc.sequence_loglikelihood = sequence
    mc.log_base_posterior = base
    return m
end

function dispersed_start(fixture, seed; attempts)
    index = findfirst(==(seed), SIR_CHAIN_SEEDS)
    index === nothing && throw(ArgumentError("Use the four SIR chain seeds"))
    state = sir_start(fixture, seed; attempts)
    disperse_infections!(state.mcmc, (-0.8, -0.4, 0.4, 0.8)[index])
    return state
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 5 || error("Expected OUTPUT MODEL TOTAL_SWEEPS ATTEMPTS SAMPLER...")
    run_suite(ARGS[1], Symbol(ARGS[2]), parse(Int, ARGS[3]), parse(Int, ARGS[4]), ARGS[5:end];
              initializer=dispersed_start)
end
