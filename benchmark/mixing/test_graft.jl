using Test
isdefined(@__MODULE__, :graft_guide) || include("guided.jl")

function _graft_test_attach(net, i, j)
    updated = deepcopy(net)
    updated.internal[Pathogen._source(i, net), i] = false
    updated.internal[j, i] = true
    return updated
end

function _graft_test_full(m, events, network, sm)
    tree, data = Pathogen._tree_data(m, events, network)
    return Pathogen.PhyloModels.loglikelihood(tree, sm, data)
end

function _graft_test_contrasts(m, events, network, sm, i, proposals)
    guide = graft_guide(m, events, network, sm, i)
    j0, t0 = Pathogen._source(i, network), events.infection[i]
    reference = graft_score(guide, j0, t0)
    full_reference = _graft_test_full(m, events, network, sm)
    @test isfinite(reference) && isfinite(full_reference)
    for (j, t) in proposals
        date = copy(events)
        date.infection[i] = t
        candidate = _graft_test_attach(network, i, j)
        local_delta = graft_score(guide, j, t) - reference
        full_delta = _graft_test_full(m, date, candidate, sm) - full_reference
        @test isapprox(local_delta, full_delta; atol=2e-8, rtol=0)
    end
    return guide
end

@testset "JC69 graft likelihood contrasts" begin
    events = Events{SIR}([-Inf, 1.0, 1.2, 4.0, 5.0, 2.9, 7.0, 3.6, 8.7, 10.9], fill(12.9, 10))
    sampled = [-Inf, 2.1, 3.0, 8.0, 5.7, 3.5, 8.1, 4.4, 9.4, 11.4]
    parent = [0, 1, 1, 2, 4, 1, 2, 3, 5, 2]
    net = TransmissionNetwork(parent .== 0, [parent[k] == j for j in eachindex(parent), k in eachindex(parent)])
    rng = MersenneTwister(743)
    sequences = [RNASeq(rand(rng, ['A', 'C', 'G', 'U'], 100)) for _ in parent]
    m = (; event_observations=EventObservations{SIR}(sampled, fill(14.0, 10), sequences))
    sm = JC69(0.52)

    # The first detached event is a transmission for 4 and a sample for 8.
    # These candidates also bracket parent samples, later transmissions, and
    # the end of a parent timeline.
    proposals = [(1, 1.75), (1, 4.45), (2, 1.8), (2, 2.6), (3, 2.55),
                 (3, 4.6), (6, 3.1), (6, 3.7)]
    guide = _graft_test_contrasts(m, events, net, sm, 4, proposals)
    _graft_test_contrasts(m, events, net, sm, 8, [(1, 2.75), (2, 3.4), (3, 4.25), (6, 3.55)])

    buffers = _graft_buffers(events, m.event_observations)
    first = graft_guide(m, events, net, sm, 4, buffers)
    expected = [graft_score(first, j, t) for (j,t) in proposals]
    graft_guide(m, events, net, JC69(0.4), 8, buffers)
    again = graft_guide(m, events, net, sm, 4, buffers)
    @test [graft_score(again, j, t) for (j,t) in proposals] == expected
    @test_throws DimensionMismatch graft_guide(m, events, net, sm, 4,
        merge(buffers, (; before_edge=zeros(4,1,1))))

    # Change one coordinate at a time. Neither choice enters the forest.
    shifted = copy(events)
    shifted.infection[4] = 3.8
    date_guide = graft_guide(m, shifted, net, sm, 4)
    parent_guide = graft_guide(m, events, _graft_test_attach(net, 4, 3), sm, 4)
    for (j, t) in proposals
        score = graft_score(guide, j, t)
        @test graft_score(date_guide, j, t) == score
        @test graft_score(parent_guide, j, t) == score
    end
end

@testset "JC69 graft contrasts on ascertained SIR benchmark" begin
    fixture = sir_fixture(:phylo_ascertained)
    m, sim = fixture.mcmc, fixture.simulation
    e, network, sm = sim.events, sim.transmission_network, sim.substitution_model
    observations = m.event_observations.infection
    acquired = sort(findall(isfinite, e.infection); by=i -> e.infection[i])
    @test length(acquired) >= 2
    first_time = minimum(e.infection[acquired])
    for i in acquired[2:min(end, 5)]
        children = findall(network.internal[i, :])
        latest = min(observations[i], e.removal[i])
        for child in children
            latest = min(latest, e.infection[child])
        end
        proposals = Tuple{Int,Float64}[]
        parent = Pathogen._source(i, network)
        people = [parent; findall(isfinite, e.infection); only(findall(==(-Inf), e.infection))]
        for j in unique(people)
            j == i && continue
            lo = max(first_time, observations[i] - 0.005, e.infection[j])
            hi = min(latest, e.removal[j])
            lo < hi || continue
            for fraction in (0.35, 0.65)
                t = lo + fraction * (hi - lo)
                t in e.infection || push!(proposals, (j, t))
            end
            length(proposals) >= 6 && break
        end
        @test !isempty(proposals)
        _graft_test_contrasts(m, e, network, sm, i, proposals)
    end
end
