# Check the full joint score from trusted local SIR benchmark exports.
# No sampler state, cached rates or incremental totals are used here.
isdefined(@__MODULE__, :sir_fixture) || include("fixtures.jl")
isdefined(@__MODULE__, :read_histories) || include("history_summary.jl")

function direct_sir_score(fixture, draws, history, row)
    m, model = fixture.mcmc, fixture.model
    sweep = history.first_sweep + row - 1
    @assert draws.sweep[sweep] == sweep
    beta, gamma = draws.κ₁[sweep], draws.Ωr₁[sweep]
    @assert 1 <= beta <= 7 && 0 < gamma <= 1
    score = -log(6.0)
    if model != :phylo_ascertained
        epsilon = draws.ϵ₁[sweep]
        @assert epsilon >= 0
        score += -log(0.0001) - epsilon / 0.0001
    end
    # The original sequence example estimates epsilon but its hazard is zero.
    outside = model == :tn ? draws.ϵ₁[sweep] : 0.0
    infection = history.infection[row, :]
    removal = history.removal[row, :]
    n = length(infection)
    @assert infection[1] == -Inf && count(==(-Inf), infection) == 1
    lo, hi = extrema(filter(isfinite, [infection; removal]))
    rate = gamma .* m.population.risks.riskfactor1
    distance = m.population.distances
    network = TransmissionNetwork(m.starting_states)

    # The first observed jump is conditional on the total initial hazard.
    # There is no waiting-time term before lo or after hi.
    total = rate[1] + outside * (n - 1) + sum(i -> distance[1,i]^(-beta), 2:n)
    score -= log(total)
    for i in 1:n
        for (t, observed, limits) in ((infection[i], m.event_observations.infection[i], m.event_extents.infection),
                                      (removal[i], m.event_observations.removal[i], m.event_extents.removal))
            @assert isfinite(t) == isfinite(observed)
            if isfinite(t)
                @assert observed - limits[2] <= t <= observed - limits[1]
            end
        end
        if isfinite(infection[i])
            j = history.source[row,i]
            if j == 0
                @assert outside > 0
                network.external[i] = true
                score += log(outside)
            else
                @assert 1 <= j <= n && infection[j] < infection[i]
                @assert isnan(removal[j]) || infection[i] < removal[j]
                network.internal[j,i] = true
                # The selected rate replaces the sum over possible parents.
                score -= beta * log(distance[j,i])
            end
        end
        if isfinite(removal[i])
            @assert infection[i] < removal[i]
            score += log(rate[i])
        end
    end

    # Integrate each hazard over its actual interval of exposure. A pair
    # contributes only while the source is infectious and the other person
    # is susceptible. This is independent of Pathogen's chronological replay.
    susceptible_end = [isnan(t) ? hi : max(lo, t) for t in infection]
    score -= outside * sum(t -> t - lo, susceptible_end)
    for j in 1:n
        isnan(infection[j]) && continue
        start = max(lo, infection[j])
        stop = isnan(removal[j]) ? hi : removal[j]
        score -= rate[j] * (stop - start)
        for i in 2:n
            duration = min(stop, susceptible_end[i]) - start
            duration > 0 && (score -= duration * distance[j,i]^(-beta))
        end
    end
    if model != :tn
        lambda = draws.λ[sweep]
        @assert 0 < lambda <= 1
        events = Events{SIR}(infection, removal)
        obs = m.event_observations
        tree, nodes = generate(Pathogen.Tree, events, obs, network)
        leaves = Dict(nodes[i] => obs.seq[i] for i in eachindex(nodes)
                      if nodes[i] !== nothing && obs.seq[i] !== nothing)
        score += Pathogen.PhyloModels.loglikelihood(tree, JC69(lambda), leaves)
    end
    return score
end

function verify_scores(folder; points=200)
    run = run_info(folder)
    model = Symbol(run.settings["model"])
    fixture = sir_fixture(model; data_seed=run.settings["data_seed"])
    return map(read_histories(run)) do history
        seed = history.seed
        draws = CSV.read(joinpath(folder, "draws-$seed.csv"), DataFrame)
        n = size(history.infection, 1)
        points > 0 || throw(ArgumentError("Use a positive number of checks"))
        rows = points >= n ? (1:n) : points == 1 ? [1] :
            round.(Int, range(1, n; length=points))
        errors = map(rows) do row
            sweep = history.first_sweep + row - 1
            return direct_sir_score(fixture, draws, history, row) - draws.log_posterior[sweep]
        end
        peak, idx = findmax(abs.(errors))
        return (; model, variant=run.name, seed, checked=length(rows),
                max_abs_error=peak, worst_sweep=history.first_sweep + rows[idx] - 1)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 2 || error("Expected OUTPUT.csv RUN_DIRECTORY...")
    rows = reduce(vcat, verify_scores.(ARGS[2:end]))
    CSV.write(ARGS[1], rows)
    @assert all(r -> r.max_abs_error < 1e-6, rows)
end
