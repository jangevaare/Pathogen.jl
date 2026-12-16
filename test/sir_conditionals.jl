function randomized_sir_history(rng, tied_removals)
  states = [State_I, State_I, State_R, State_S, State_S, State_S, State_S, State_S]
  n = length(states)
  dates = cumsum(0.25 .+ 0.5 .* rand(rng, 4))
  infection = [-Inf; -Inf; -Inf; dates[randperm(rng, 4)]; NaN]
  late = last(dates) + 2.0 + rand(rng)
  removal = [first(dates) + rand(rng) - 0.5, NaN, -Inf,
             late, late + (tied_removals ? 0.0 : rand(rng)), NaN,
             infection[7] + 0.5 + rand(rng), NaN]
  observed_infection = copy(infection)
  for id in findall(isfinite, infection)
    delay = 0.25 + 0.5 * rand(rng)
    if isfinite(removal[id])
      delay = min(delay, (removal[id] - infection[id]) / 2)
    end
    observed_infection[id] += delay
  end
  observed_removal = removal .+ (2.0 .+ 2.0 .* rand(rng, n))
  rates = DataFrame(spark=10.0 .^ (4 .* rand(rng, n) .- 2),
                    removal=10.0 .^ (4 .* rand(rng, n) .- 2),
                    susceptibility=0.25 .+ rand(rng, n),
                    transmissibility=0.25 .+ rand(rng, n))
  pop = Population(rates, 10.0 .^ (4 .* rand(rng, n, n) .- 2))
  rf = RiskFunctions{SIR}((p, pop, i) -> pop.risks.spark[i],
    (p, pop, i) -> pop.risks.susceptibility[i],
    (p, pop, i, j) -> pop.distances[j, i],
    (p, pop, i) -> pop.risks.transmissibility[i],
    (p, pop, i) -> pop.risks.removal[i])
  rp = RiskParameters{SIR}((Float64[] for _ in 1:5)...)
  return Events{SIR}(infection, removal), EventObservations{SIR}(observed_infection, observed_removal),
         states, pop, rf, rp
end

function sir_test_translate(events, state, ids, displacement)
  shifted = copy(events)
  shifted[state][ids] .+= displacement
  return shifted
end

function sir_test_legal(events, obs, extents, parents)
  for (state, limits) in ((State_I, extents.infection), (State_R, extents.removal))
    for i in eachindex(events[state])
      date = events[state][i]
      if isfinite(date) && !(obs[state][i] - limits[2] <= date <= obs[state][i] - limits[1])
        return false
      end
    end
  end
  for i in eachindex(parents)
    infection, removal = events.infection[i], events.removal[i]
    if isfinite(removal) && !(infection < removal && obs.infection[i] <= removal)
      return false
    end
    parent = parents[i]
    if parent != 0
      parent_removal = events.removal[parent]
      if !(events.infection[parent] < infection && (isnan(parent_removal) || infection < parent_removal))
        return false
      end
    end
  end
  return true
end

function sir_test_endpoint_ids(events)
  dates = convert(Vector{Float64}, events)
  first_date, last_date = extrema(filter(isfinite, dates))
  return findfirst(==(first_date), dates), findfirst(==(last_date), dates)
end

function sir_test_joint_score(events, rf, rp, pop, states, network)
  ll, tx_rates, transmissions = Pathogen.loglikelihood(rp, rf, events, pop, states)
  parent_terms = Pathogen._network_logprobabilities(network, tx_rates, nothing, transmissions, states)
  return ll + sum(parent_terms)
end

@testset "Random SIR line densities agree with full replay" begin
  rng = StableRNG(8491)
  extents = EventExtents{SIR}((0.125, 8.0), (0.25, 8.0))
  reordered_first = reordered_last = false
  for trial in 1:16
    events, obs, states, pop, rf, rp = randomized_sir_history(rng, trial % 3 == 0)
    n = length(states)
    infected = findall(isfinite, events.infection)
    removed = findall(isfinite, events.removal)
    cache = Pathogen.TransmissionRateCache(n)
    Pathogen.loglikelihood(rp, rf, events, pop, states; transmission_rate_cache=cache)
    rates = Pathogen._sir_rates(rf, rp, pop, events, cache)
    original_first, original_last = sir_test_endpoint_ids(events)
    # Vary the retained network while keeping the history and static rates fixed.
    for named in (false, true)
      network = TransmissionNetwork(states)
      children = [Int[] for _ in states]
      parents = zeros(Int, n)
      for id in infected
        if named
          eligible = findall(j -> events.infection[j] < events.infection[id] &&
            (isnan(events.removal[j]) || events.infection[id] < events.removal[j]), 1:n)
          parent = rand(rng, eligible)
          parents[id] = parent
          push!(children[parent], id)
          Pathogen.update!(network, EndogenousTransmission(id, parent))
        else
          Pathogen.update!(network, ExogenousTransmission(id))
        end
      end
      joint = sir_test_joint_score(events, rf, rp, pop, states, network)
      @test isfinite(joint)

      directions = [(State_I, [id]) for id in infected]
      append!(directions, [(State_R, [id]) for id in removed])
      push!(directions, (State_I, infected[randperm(rng, length(infected))[1:2]]), (State_I, infected))
      line, reverse = Pathogen._SIRLine(n), Pathogen._SIRLine(n)
      for (state, ids) in directions
        @testset "history $trial named=$named state=$state ids=$ids" begin
          coordinate = state == State_R ? first(ids) : ids
          Pathogen._sir_line!(line, rates, events, extents, obs, network, children, coordinate)
          @test line.lower < 0 < line.upper
          @test first(line.segments).left == line.lower
          @test last(line.segments).right == line.upper
          integrated(displacement) = sum(s.slope * clamp(displacement - s.left, 0.0, s.right - s.left)
                                         for s in line.segments)
          at_zero = integrated(0.0)
          for segment in line.segments, fraction in (0.2, 0.5, 0.8)
            displacement = segment.left + fraction * (segment.right - segment.left)
            shifted = sir_test_translate(events, state, ids, displacement)
            @test sir_test_legal(shifted, obs, extents, parents)
            shifted_joint = sir_test_joint_score(shifted, rf, rp, pop, states, network)
            @test isapprox(integrated(displacement) - at_zero, shifted_joint - joint; atol=1e-9, rtol=1e-11)
            first_id, last_id = sir_test_endpoint_ids(shifted)
            reordered_first |= first_id != original_first
            reordered_last |= last_id != original_last
          end

          # The support ends as soon as an observation or parent constraint fails.
          for displacement in (line.lower - 1e-7, line.upper + 1e-7)
            @test !sir_test_legal(sir_test_translate(events, state, ids, displacement), obs, extents, parents)
          end
          displacement = line.lower + 0.37 * (line.upper - line.lower)
          shifted = sir_test_translate(events, state, ids, displacement)
          Pathogen._sir_line!(reverse, rates, shifted, extents, obs, network, children, coordinate)
          @test isapprox(reverse.lower, line.lower - displacement; atol=1e-12)
          @test isapprox(reverse.upper, line.upper - displacement; atol=1e-12)
        end
      end
    end
  end
  @test reordered_first && reordered_last
end
