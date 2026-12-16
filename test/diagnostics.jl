@testset "Stored diagnostic draws" begin
  original = Events{SIR}([-Inf, 1.0, 2.0, NaN], [3.0, 4.0, 5.0, NaN])
  changed = Events{SIR}([-Inf, 1.25, 2.0, NaN], [3.0, 4.25, 5.0, NaN])
  extended = Events{SIR}([-Inf, 1.25, 2.0, NaN], [3.0, 4.25, 5.5, NaN])
  internal = falses(4, 4)
  internal[1, 2] = true
  internal[2, 3] = true
  network = TransmissionNetwork([true, false, false, false], internal)
  internal[1, 2] = false
  outside = TransmissionNetwork([true, true, false, false], internal)
  risk = RiskParameters{SIR}([0.2], nothing, nothing, nothing, [0.5])
  moved = RiskParameters{SIR}([0.25], nothing, nothing, nothing, [0.5])

  chain = Pathogen.MarkovChain{SIR, TNILM}(original, network, risk, -100.0)
  append!(chain.events, [original, changed, extended])
  append!(chain.transmission_network, [network, outside, outside])
  append!(chain.risk_parameters, [copy(risk), risk, moved])
  append!(chain.log_posterior, [-4.0, -3.0, -2.0])
  chain.iterations = 3
  custom = (completed_sweep=draw -> draw.sweep, chain_id=draw -> draw.chain,
            absent=draw -> missing)

  draws = diagnostic_draws([chain, chain]; burnin=1, event_ids=(1, 2, 4),
                          parents=((1, 2), (0, 2), (0, 1)), custom=custom,
                          prior_only=("ϵ₁",), graph=true)
  quantity(name) = findfirst(==(name), draws.names)
  @test draws.chains == [1, 2]
  @test draws.sweeps == [2:3, 2:3]
  @test draws.values[1][:, quantity("completed_sweep")] == [2.0, 3.0]
  @test draws.values[1][:, quantity("log_posterior")] == [-3.0, -2.0]
  @test draws.values[2][:, quantity("chain_id")] == [2.0, 2.0]
  @test draws.values[1][:, quantity("mean_infection_time")] == [1.625, 1.625]
  @test draws.values[1][:, quantity("infection_time_span")] == [0.75, 0.75]
  @test draws.values[1][:, quantity("mean_infectious_duration")] == [3.0, 3.25]
  @test draws.values[1][:, quantity("external_source_count")] == [1.0, 1.0]
  @test draws.values[1][:, quantity("largest_cluster_size")] == [2.0, 2.0]
  @test draws.values[1][:, quantity("max_secondary_cases")] == [1.0, 1.0]
  @test draws.values[1][:, quantity("parent_1_to_2")] == [0.0, 0.0]
  @test draws.values[1][:, quantity("parent_0_to_2")] == [1.0, 1.0]
  @test draws.values[1][:, quantity("infection_time_2")] == [1.25, 1.25]
  @test all(ismissing, draws.values[1][:, quantity("infection_time_4")])
  @test all(ismissing, draws.values[1][:, quantity("parent_0_to_1")])
  @test all(ismissing, draws.values[1][:, quantity("absent")])
  @test draws.roles[quantity("infection_time_1")] == :initial
  @test draws.roles[quantity("parent_0_to_1")] == :initial
  @test draws.roles[quantity("initial_count")] == :structural
  @test draws.roles[quantity("infected_count")] == :structural
  @test draws.roles[quantity("infection_time_4")] == :absent
  @test draws.roles[quantity("ϵ₁")] == :prior_only

  current = Pathogen._diagnostic_saved_draw(chain, 2, 1)
  scalar = diagnostic_values(current; event_ids=(1, 2, 4),
                             parents=((1, 2), (0, 2), (0, 1)), custom=custom,
                             prior_only=("ϵ₁",), graph=true)
  @test scalar.names == draws.names
  @test scalar.roles == draws.roles
  @test isequal(scalar.values, draws.values[1][1, :])

  all_draws = diagnostic_draws([chain])
  @test all_draws.sweeps == [1:3]
  posterior = findfirst(==("log_posterior"), all_draws.names)
  @test all_draws.values[1][:, posterior] == [-4.0, -3.0, -2.0]
  @test_throws ArgumentError diagnostic_draws([chain]; burnin=-1)
  @test_throws ArgumentError diagnostic_draws([chain]; burnin=3)
  @test_throws ArgumentError diagnostic_draws([chain]; event_ids=(5,))
  @test_throws ArgumentError diagnostic_draws([chain]; parents=((2, 2),))
  @test_throws ArgumentError diagnostic_draws([chain]; prior_only=("not present",))
  @test_throws ArgumentError diagnostic_draws([chain]; custom=(log_posterior=draw -> 0.0,))
  @test_throws ArgumentError diagnostic_draws([chain]; custom=(nonscalar=draw -> [1.0],))

  movement = diagnostic_movement([chain]; burnin=1)
  @test movement.draws == [2]
  @test movement.mean_event_change_fraction ≈ [0.3]
  @test movement.no_event_change_fraction == [0.0]
  @test movement.network_change_fraction == [0.5]
  @test movement.mean_changed_parents == [0.5]
  @test movement.risk_change_fraction == [0.5]
  @test ismissing(movement.substitution_change_fraction[1])
  @test diagnostic_movement([chain]).no_event_change_fraction ≈ [1 / 3]

  phylo = Pathogen.MarkovChain{SIR, PhyloILM}(original, network, risk, JC69(0.1), -10.0)
  push!(phylo.events, changed)
  push!(phylo.transmission_network, outside)
  push!(phylo.risk_parameters, risk)
  push!(phylo.substitution_model, JC69(0.2))
  push!(phylo.log_posterior, -6.0)
  phylo.iterations = 1
  phylo_draws = diagnostic_draws([phylo])
  @test phylo_draws.values[1][1, findfirst(==("λ"), phylo_draws.names)] == 0.2
  @test diagnostic_movement([phylo]).substitution_change_fraction == [1.0]

  exposed = (events=Events{SEI}([-Inf, 1.0, NaN], [0.5, 1.5, NaN]),
             network=TransmissionNetwork([true, true, false], falses(3, 3)),
             risk_parameters=RiskParameters{SEI}([0.1], nothing, nothing, nothing, [1.0]),
             substitution_model=nothing, log_posterior=-3.0)
  exposed_values = diagnostic_values(exposed; event_ids=(1,))
  exposed_quantity(name) = findfirst(==(name), exposed_values.names)
  @test exposed_values.values[exposed_quantity("mean_infection_time")] == 1.5
  @test exposed_values.values[exposed_quantity("mean_latency_duration")] == 0.5
  @test exposed_values.values[exposed_quantity("external_source_count")] == 1.0
  @test exposed_values.roles[exposed_quantity("exposure_time_1")] == :initial
  @test exposed_values.roles[exposed_quantity("infection_time_1")] == :sampled
end
