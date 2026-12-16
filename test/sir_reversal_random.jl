function sir_reversal_replay_fixture(rng, source; early_removal=false, missing_removal=false)
  n = 10
  grandparent, index, parent, early, child, late, descendant, unrelated,
    survivor, removed = randperm(rng, n)
  a = 2.0 + rand(rng)
  b = a + 2.0 + rand(rng)
  states = fill(State_S, n)
  states[index] = State_I
  states[removed] = State_R
  source == :finite || (states[grandparent] = State_I)
  events = Events{SIR}(states)
  events.infection[grandparent] = source == :finite ? a - 1.0 : -Inf
  events.infection[parent] = a
  events.infection[early] = a + 0.5 + 0.25 * rand(rng)
  events.infection[child] = b
  events.infection[late] = b + 0.5 + 0.25 * rand(rng)
  events.infection[descendant] = b + 1.0 + 0.25 * rand(rng)
  events.infection[unrelated] = a + 1.65
  events.removal[grandparent] = a + 1.8
  events.removal[early] = a + 1.3 + 0.25 * rand(rng)
  events.removal[index] = early_removal ? a - 0.25 : NaN
  events.removal[parent] = missing_removal ? NaN : b + 2.0 + 0.25 * rand(rng)
  events.removal[child] = missing_removal ? NaN : b + 2.5 + 0.25 * rand(rng)

  infection_reports = events.infection .+ 0.5
  infection_reports[parent] = b + 0.5 + 0.25 * rand(rng)
  infection_reports[child] = b + 0.5 + 0.25 * rand(rng)
  infection_reports[unrelated] = b + 0.5
  obs = EventObservations{SIR}(infection_reports, events.removal .+ 0.5)
  extents = EventExtents{SIR}((0.1, 4.5), 1.5)

  parents = zeros(Int, n)
  parents[survivor] = -1
  parents[parent] = source == :external ? 0 : grandparent
  parents[early] = parents[child] = parents[late] = parent
  parents[descendant] = child
  # Specify the expected history directly by role so the reference does
  # not depend on either the optimized likelihood or its state update.
  proposed_events = deepcopy(events)
  proposed_events.infection[parent] = b
  proposed_events.infection[child] = a
  proposed_parents = copy(parents)
  proposed_parents[child] = parents[parent]
  proposed_parents[parent] = proposed_parents[early] = child

  pop = Population(DataFrame(sparks=0.2 .+ rand(rng, n),
                             susceptibility=0.2 .+ rand(rng, n),
                             infectiousness=0.2 .+ rand(rng, n),
                             removal=0.2 .+ rand(rng, n)), 0.2 .+ rand(rng, n, n))
  rf = RiskFunctions{SIR}((p, pop, i) -> pop.risks[i, :sparks],
                          (p, pop, i) -> pop.risks[i, :susceptibility],
                          (p, pop, i, j) -> pop.distances[j, i],
                          (p, pop, i) -> pop.risks[i, :infectiousness],
                          (p, pop, i) -> pop.risks[i, :removal])
  rp = RiskParameters{SIR}((Float64[] for _ in 1:5)...)
  return (events=events, proposed_events=proposed_events, obs=obs, extents=extents,
          parents=parents, proposed_parents=proposed_parents, states=states, pop=pop,
          rf=rf, rp=rp, grandparent=grandparent, index=index, parent=parent, early=early,
          child=child, unrelated=unrelated, survivor=survivor)
end

function sir_reversal_replay_score(fixture, events, parents)
  ll, tr, ids = Pathogen.loglikelihood(fixture.rp, fixture.rf, events,
                                      fixture.pop, fixture.states)
  for id in ids
    source = parents[id]
    weight = source == 0 ? tr.external[id] : tr.internal[source, id]
    ll += log(weight / (tr.external[id] + sum(tr.internal[:, id])))
  end
  return ll
end

@testset "SIR transmission reversals match fresh epidemic replay" begin
  rng = StableRNG(812643)
  for source in (:index, :finite, :external), early_removal in (false, true),
      missing_removal in (false, true), trial in 1:4
    f = sir_reversal_replay_fixture(rng, source;
                                    early_removal=early_removal,
                                    missing_removal=missing_removal)
    rates = Pathogen._sir_rates(f.rf, f.rp, f.pop, f.events)
    original = sir_reversal_replay_score(f, f.events, f.parents)
    proposed = sir_reversal_replay_score(f, f.proposed_events, f.proposed_parents)
    @test isfinite(original) && isfinite(proposed)

    events, parents = deepcopy(f.events), copy(f.parents)
    delta = Pathogen._sir_reversal_logratio(events, parents, f.obs, f.extents, rates, f.child)
    @test delta ≈ proposed - original atol=1e-10 rtol=0.0
    @test isequal(events.infection, f.events.infection)
    @test isequal(events.removal, f.events.removal)
    @test parents == f.parents

    Pathogen._reverse_transmission!(events, parents, f.child)
    @test isequal(events.infection, f.proposed_events.infection)
    @test isequal(events.removal, f.events.removal)
    @test parents == f.proposed_parents
    network = Pathogen._parents_network(parents)
    @test network.external == (parents .== 0)
    @test network.internal == [parents[i] == j for j in eachindex(parents),
                                                i in eachindex(parents)]

    reverse = Pathogen._sir_reversal_logratio(events, parents, f.obs, f.extents, rates, f.parent)
    @test reverse ≈ original - proposed atol=1e-10 rtol=0.0
    @test delta + reverse ≈ 0.0 atol=1e-10
    Pathogen._reverse_transmission!(events, parents, f.parent)
    @test isequal(events.infection, f.events.infection)
    @test isequal(events.removal, f.events.removal)
    @test parents == f.parents
  end
end

@testset "SIR transmission reversal support" begin
  f = sir_reversal_replay_fixture(StableRNG(433), :index; missing_removal=true)
  rates = Pathogen._sir_rates(f.rf, f.rp, f.pop, f.events)
  ratio = (events, obs, id) ->
    Pathogen._sir_reversal_logratio(events, f.parents, obs, f.extents, rates, id)
  @test ratio(f.events, f.obs, f.index) == -Inf
  @test ratio(f.events, f.obs, f.parent) == -Inf  # Its parent was infectious initially.
  @test ratio(f.events, f.obs, f.survivor) == -Inf

  obs = deepcopy(f.obs)
  obs.infection[f.parent] = f.events.infection[f.child]
  @test ratio(f.events, obs, f.child) == -Inf
  obs = deepcopy(f.obs)
  obs.infection[f.child] = f.events.infection[f.parent] + f.extents.infection[2] + 0.1
  @test ratio(f.events, obs, f.child) == -Inf
  for time in f.events.infection[[f.parent, f.child]]
    events = deepcopy(f.events)
    events.infection[f.unrelated] = time
    @test ratio(events, f.obs, f.child) == -Inf
  end

  # Each forbidden edge has positive alternatives at its infection event,
  # so only the selected parent probability removes support.
  for blocked in (:external, :grandparent, :reversal, :early_child)
    source = blocked == :external ? :external : :index
    f = sir_reversal_replay_fixture(StableRNG(714), source)
    if blocked == :external
      f.pop.risks[f.child, :sparks] = 0.0
    elseif blocked == :grandparent
      f.pop.distances[f.grandparent, f.child] = 0.0
    else
      recipient = blocked == :reversal ? f.parent : f.early
      f.pop.distances[f.child, recipient] = 0.0
    end
    @test isfinite(sir_reversal_replay_score(f, f.events, f.parents))
    @test sir_reversal_replay_score(f, f.proposed_events, f.proposed_parents) == -Inf
    rates = Pathogen._sir_rates(f.rf, f.rp, f.pop, f.events)
    @test Pathogen._sir_reversal_logratio(f.events, f.parents, f.obs, f.extents,
                                         rates, f.child) == -Inf
  end
end
