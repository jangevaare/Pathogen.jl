using LinearAlgebra
isdefined(@__MODULE__, :sir_fixture) || include("fixtures.jl")

# This reference intentionally uses full Pathogen replay, independent of the
# specialized conditional evaluator used by the four samplers.
function replay_and_initial_rate(f, x)
    model, sim = f.mcmc, f.simulation
    rp = RiskParameters{SIR}([x[1]], Float64[], [x[2]], Float64[], [x[3]])
    rf, pop, states = model.risk_functions, model.population, model.starting_states
    ll, rates, ids = Pathogen.loglikelihood(rp, rf, sim.events, pop, states)
    parents = Pathogen._network_logprobabilities(sim.transmission_network, rates, nothing, ids, states)
    initial = Pathogen.initialize(Pathogen.TransmissionRates, states, pop, rf, rp)
    total = sum(Pathogen.initialize(Pathogen.EventRates, initial, states, pop, rf, rp))
    return ll + sum(parents) + Pathogen.logprior(rp, model.risk_priors), total
end

# Gauss-Legendre nodes and weights on (0, 1) from the Jacobi matrix.
function unit_rule(n)
    k = 1:n-1
    result = eigen(SymTridiagonal(zeros(n), k ./ sqrt.(4 .* k.^2 .- 1)))
    return (result.values .+ 1) ./ 2, result.vectors[1,:].^2
end

function coordinate_rule(f, anchor, axis, n)
    u, weights = unit_rule(n)
    prior = f.mcmc.risk_priors[axis]
    if axis == 1
        base = mean(prior)
        nodes = base .* u ./ (1 .- u)
        weights .*= base ./ (1 .- u).^2
    else
        span = maximum(prior) - minimum(prior)
        nodes = minimum(prior) .+ span .* u
        weights .*= span
    end
    rates = similar(nodes)
    x = copy(anchor)
    logprob = similar(nodes)
    for i in eachindex(nodes)
        x[axis] = nodes[i]
        value, h = replay_and_initial_rate(f, x)
        # The selected jump terms, priors and integrated hazards separate
        # by coordinate. Remove only the nonseparable first-rate denominator.
        logprob[i] = value + log(h)
        rates[i] = h
    end
    weights .*= exp.(logprob .- maximum(logprob))
    return (; nodes, weights, rates)
end

function conditional_reference(f, n)
    f.model == :tn || throw(ArgumentError("This quadrature is for the TN notebook fixture"))
    anchor = [0.0001, 4.0, 0.1]
    _, h = replay_and_initial_rate(f, anchor)
    a, b, c = [coordinate_rule(f, anchor, i, n) for i in 1:3]
    marginals = zeros(n,3)
    for k in 1:n, j in 1:n, i in 1:n
        # The initial total is additive in sparks, distance risk and
        # removal. Each coordinate slice contains two copies of fixed terms.
        total = a.rates[i] + b.rates[j] + c.rates[k] - 2h
        total > 0 || error("Nonpositive initial hazard")
        p = a.weights[i] * b.weights[j] * c.weights[k] / total
        marginals[i,1] += p
        marginals[j,2] += p
        marginals[k,3] += p
    end
    rows = map(enumerate((a,b,c))) do (i,rule)
        w = marginals[:,i] / sum(marginals[:,i])
        avg = dot(w, rule.nodes)
        sd = sqrt(dot(w, (rule.nodes .- avg).^2))
        (; mean=avg, sd)
    end
    return rows
end
