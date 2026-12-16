using Test
isdefined(@__MODULE__, :GuidedInfections) || include("guided.jl")

@testset "The parent changes the mass of the two time intervals" begin
    e = Events{SIR}([-Inf, 1.0, 1.5], [2.0, 5.0, 6.0])
    obs = EventObservations{SIR}([-Inf, 1.25, 3.0], [2.5, 5.5, 6.5])
    bounds = EventExtents{SIR}(2.0, 2.0)
    network = TransmissionNetwork([true, false, false], Bool[0 1 1; 0 0 0; 0 0 0])
    w = [0.0 2.0 0.8; 0.0 0.0 0.7; 0.0 0.0 0.0]
    rates = Pathogen._SIRRates(zeros(3), ones(3), w, Pathogen._RateSum(3.8,0), Pathogen._RateSum())
    p = _pool_line(e, network, rates, bounds, obs, 3)
    @test (p.lo, p.anchor, p.hi) == (1.0,2.0,3.0)
    left, right = p.line.segments
    @test (left.left, left.right, right.left, right.right) == (-1.0,0.0,0.0,1.0)
    @test left.slope ≈ -0.5
    @test right.slope ≈ 0.3
    # From day 1 through day 2 both sources can transmit. After day 2
    # only the second remains, so the jump factor falls from 1.5 to 0.7.
    a = 1.5 * (-expm1(-0.5))/0.5
    b = 0.7 * exp(-0.5) * expm1(0.3)/0.3
    @test exp(Pathogen._log_difference(left.logmass, right.logmass)) ≈ a/b
    @test _pool_line(e, network, rates, bounds, obs, 2) === nothing
    alternate = Events{SIR}([-Inf,1.0,2.25], copy(e.removal))
    other = TransmissionNetwork([true,false,false], Bool[0 1 0; 0 0 1; 0 0 0])
    reverse = _pool_line(alternate, other, rates, bounds, obs, 3)
    @test p.line.segments == reverse.line.segments
    state = [State_I, State_S, State_S]
    population = Population(DataFrame(rate=ones(3)), w)
    rf = RiskFunctions{SIR}((p,pop,i) -> 0.0, (p,pop,i) -> 1.0,
        (p,pop,i,j) -> pop.distances[j,i], (p,pop,i) -> 1.0, (p,pop,i) -> 1.0)
    rp = RiskParameters{SIR}(Float64[], Float64[], Float64[], Float64[], Float64[])
    function joint(events, net)
        ll, tr, ids = Pathogen.loglikelihood(rp, rf, events, population, state)
        return ll + sum(Pathogen._network_logprobabilities(net, tr, nothing, ids, state))
    end
    @test joint(alternate, other)-joint(e, network) ≈ log(0.7/0.8) - 0.5*0.5 + 0.3*0.25
    single = deepcopy(rates)
    single.pair[2,3] = 0
    @test length(_pool_line(e, network, single, bounds, obs, 3).line.segments) == 1
    @test _pool_line(e, network, rates, EventExtents{SIR}(0.0,2.0), obs, 3) === nothing
    rng = MersenneTwister(5)
    draws = [_pool_draw(rng, e, rates, 3, p) for _ in 1:15_000]
    @test all(x -> 1 < last(x) < 3 && (first(x) == 2 || last(x) < 2), draws)
    @test count(x -> last(x) < 2, draws)/length(draws) ≈ a/(a+b) atol=0.015
    @test count(x -> first(x) == 1, draws)/length(draws) ≈ (0.8/1.5)*a/(a+b) atol=0.015
end

@testset "A deliberately imperfect sequence guide still balances" begin
    proposal = [0.15,0.35,0.50]
    likelihood = [0.2,0.9,0.05]
    target = proposal .* likelihood
    for guide in (ones(3), [0.4,0.1,0.8]), k in (2,3)
        P = zeros(3,3)
        for x in 1:3, auxiliary in Iterators.product(ntuple(_ -> 1:3, k-1)...)
            pool = [x, auxiliary...]
            p = prod(j -> proposal[j], auxiliary)
            for y in pool
                probability = p * guide[y]/sum(guide[pool])
                ratio = _guide_logratio(log(likelihood[x]), log(likelihood[y]),
                                        log(guide[x]), log(guide[y]))
                accept = min(1.0, exp(ratio))
                P[x,y] += probability*accept
                P[x,x] += probability*(1-accept)
            end
        end
        @test vec(sum(P; dims=2)) ≈ ones(3)
        @test target .* P ≈ transpose(target .* P)
        if k == 2 && all(isone, guide)
            @test P[2,3] ≈ proposal[3]*likelihood[3]/likelihood[2]/2
        end
    end
end

@testset "Two guide updates balance with one final sequence check" begin
    # Two binary coordinates. The two local guides need not be the
    # conditionals of any single reference sequence likelihood.
    epidemic = [1.0,4.0,2.0,3.0]
    sequence = [0.4,0.8,0.09,0.2]
    target = epidemic .* sequence
    guides = ([0.04,0.7,0.9,0.1], [0.4,0.6,0.25,0.8])
    function pool(x, bit)
        y = 1 + xor(x-1, bit)
        a = guides[bit]
        p = epidemic[y]/(epidemic[x]+epidemic[y]) * a[y]/(a[x]+a[y])
        return ((y, p, log(a[y])-log(a[x])), (x, 1-p, 0.0))
    end
    P = zeros(4,4)
    unchecked = zeros(4,4)
    for x in 1:4, i in 1:2, j in 1:2
        for (y, p, a) in pool(x,i), (z, q, b) in pool(y,j)
            mass = p*q/4
            logratio = _guide_logratio(log(sequence[x]), log(sequence[z]), 0.0, a+b)
            accept = min(1.0, exp(logratio))
            P[x,z] += mass * accept
            P[x,x] += mass * (1-accept)
            unchecked[x,z] += mass
        end
    end
    @test vec(sum(P; dims=2)) ≈ ones(4)
    @test target .* P ≈ transpose(target .* P)
    @test !(target .* unchecked ≈ transpose(target .* unchecked))
end

@testset "The guide preserves the full joint score" for model in (:phylo,:phylo_ascertained),
                                                       path in (false,true)
    f = sir_fixture(model)
    p = sir_start(f, 11235; attempts=100)
    m = p.mcmc
    sampler = guided_configuration(f, path ? "guide6x32_path_parents2" : "guide6x32_parents2")
    @test sampler.event_times.joint_check == path
    function run(parts)
        fit, rng = deepcopy(m), copy(p.rng)
        for n in parts
            iterate!(rng, fit, n, sampler; progress=false, adapt_cov=4, adapt_until=7)
        end
        return only(fit.markov_chains), rand(rng)
    end
    mc, z = run([16])
    split, more = run([3,6,7])
    @test z == more && mc.log_posterior == split.log_posterior
    @test all(i -> isequal(mc.events[i].infection,split.events[i].infection) &&
                  mc.transmission_network[i].internal == split.transmission_network[i].internal, 1:17)
    @test all(x -> x.events.info.guide_attempts == 6, mc.statistics)
    @test all(x -> x.events.info.guide_checks <= (path ? 1 : 6), mc.statistics)
    @test all(x -> x.events.info.guide_accepted <= x.events.info.guide_checks, mc.statistics)
    @test sum(x -> x.events.info.guide_changed, mc.statistics) > 1
    @test maximum(x -> x.events.info.max_guide_error, mc.statistics) < 1e-7
    for i in eachindex(mc.events)
        rp, sm = mc.risk_parameters[i], mc.substitution_model[i]
        e, net = mc.events[i], mc.transmission_network[i]
        ll, rates, ids = Pathogen.loglikelihood(rp, m.risk_functions, e, m.population, m.starting_states)
        terms = Pathogen._parent_terms(m, net, rates, ids)
        seq = Pathogen._sequence_score(m, e, net, sm, Pathogen._BlockStats())
        fresh = ll + sum(terms) + seq + Pathogen.logprior(sm, m.substitution_model_prior) +
                Pathogen.logprior(rp, m.risk_priors)
        @test mc.log_posterior[i] ≈ fresh atol=1e-7
    end
end

@testset "Rejecting a path keeps the incoming dates, network and sequence score" begin
    f = sir_fixture(:phylo)
    p = sir_start(f, 11235; attempts=100)
    m = p.mcmc
    mc = only(m.markov_chains)
    w = Pathogen._sweep_work(m)
    stats = Pathogen._BlockStats()
    s = Pathogen._current(mc, w, stats)
    e, net = s.events, s.network
    original = copy(e.infection), copy(net.internal)
    # A deliberately impossible positive log probability forces rejection.
    s.sequence = 1e8
    rates = Pathogen._sir_rates(m.risk_functions, s.risk, m.population, e, w.cache)
    ids = findall(isfinite, e.infection)
    buffers = _graft_buffers(e, m.event_observations)
    result = _guide_path!(p.rng, m, s, rates, ids, 16, 16, stats, buffers)
    @test stats.proposals == 1 && stats.accepted == 0
    @test result.changed == result.sources == 0
    @test s.sequence == 1e8 && s.events === e && s.network === net
    @test isequal(original[1], s.events.infection) && original[2] == s.network.internal
end
