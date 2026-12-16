using Test
isdefined(@__MODULE__, :summarize_histories) || include("history_summary.jl")
isdefined(@__MODULE__, :pair_draws) || include("pair_check.jl")

@testset "The warmup line preserves parent indicator limits in Plots" begin
    draws = (names=["infection_time_2", "parent_0_to_2", "parent_1_to_2"],
             roles=fill(:sampled,3), chains=1:4, sweeps=fill(1:15,4),
             values=[hcat(21:35,ones(15),zeros(15)) for _ in 1:4])
    for b in (0, 5)
        figure = Plots.plot(diagnostic_trace(draws; warmup=b))
        @test last(Plots.ylims(figure[1])) >= 35
        for k in (2, 3)
            lo, hi = Plots.ylims(figure[k])
            @test lo <= 0 && hi >= 1
        end
    end
end

function handcrafted_histories()
    n = 12
    dates = [10.0, 15.0, 11.0, 14.0, 13.0, 12.0, 14.0, 10.0, 12.0, 13.0, 11.0, 15.0]
    return map([11, 22]) do seed
        a = seed == 11
        infection = hcat(fill(-Inf, n), fill(a ? 4.0 : 7.0, n),
                         a ? dates : reverse(dates) .+ 1, fill(NaN, n),
                         a ? [20.0, 21.0, 22.0, fill(NaN, n - 3)...] : fill(NaN, n))
        removal = infection .+ 2
        removal[:, 1] = collect(1.0:n)
        outside = a ? 9 : 3
        source = Int32.(hcat(zeros(Int, n), [zeros(Int, outside); ones(Int, n - outside)],
                             fill(a ? 1 : 2, n), fill(-1, n),
                             a ? [0, -1, 1, fill(-1, n - 3)...] : fill(-1, n)))
        return (; seed, first_sweep=4, infection, removal, source)
    end
end

@testset "Time budgets truncate both infection dates and source frequencies" begin
    histories = handcrafted_histories()
    run = (folder="sample", name="a", seeds=[11,22], warmup=3, settings=Dict("total"=>15),
           initialization=2.0, warmup_time=3.0, ends=[9,15], costs=[1.0,2.0])
    early = history_prefix(run, histories, 1, "fit_cap")
    full = history_prefix(run, histories, 2, "production_cap")
    @test early.id == 1:5 && all(==(6), early.per_chain)
    @test all(==(6.0), early.total_seconds)
    @test early.frozen_chains[2] == 1 && full.frozen_chains[2] == 0
    @test early.mean[3] == sum(sum(h.infection[1:6,3]) for h in histories) / 12
    @test ismissing(early.max_tv[1]) && full.max_tv[3] == 1.0
    @test ismissing(early.lowest_chain_mean[1]) && ismissing(full.highest_chain_mean[4])
    @test full.draws == fill(24, 5)
    @test full.rhat[3] == history_event_diagnostics(histories, 2.0).rhat[3]
end

@testset "History times use full, separate production chains" begin
    histories = handcrafted_histories()
    centered = history_event_draws(histories, :centered_infection_time)
    @test centered.chains == [11, 22]
    @test centered.sweeps == [4:15, 4:15]
    @test centered.roles == [:initial, :sampled, :sampled, :absent, :sampled]
    @test isnan(centered.values[1][1, 1])
    @test centered.values[1][1, 2] ≈ 4 - (4 + 10 + 20) / 3
    @test sum(filter(isfinite, centered.values[1][1, :])) ≈ 0 atol=1e-12

    table = history_event_diagnostics(histories, 2.0)
    diag(kind, id) = only(row for row in eachrow(table) if row.kind == kind && row.id == id)
    @test size(table, 1) == 20
    @test all(==(24), table.draws)
    @test diag(:infection_time, 1).status == :all_missing
    @test diag(:infection_time, 2).status == :disagreeing_constants
    @test diag(:infection_time, 4).role == :absent
    @test diag(:infection_time, 5).status == :partial_missing
    @test diag(:infection_time, 5).finite_draws == 3
    @test diag(:removal_time, 1).finite_draws == 24
    @test diag(:infectious_duration, 1).status == :all_missing
    @test diag(:infectious_duration, 3).status == :constant
    @test diag(:infectious_duration, 3).mean == 2
    varying = diag(:infection_time, 3)
    @test isfinite(varying.rhat)
    @test varying.bulk_per_second ≈ varying.ess_bulk / 2

    summary = history_event_summary(table)
    infection = only(row for row in eachrow(summary) if row.kind == :infection_time)
    @test infection.rhat_unavailable_fraction == 4 / 5
    @test infection.worst_rhat_id == 3
    @test infection.rhat_median == infection.rhat_p90 == infection.rhat_max == varying.rhat
    @test infection.rhat_over_1_01 == (varying.rhat > 1.01)
    @test infection.bulk_per_second_median ≈ varying.bulk_per_second
    durations = only(row for row in eachrow(summary) if row.kind == :infectious_duration)
    @test ismissing(durations.worst_rhat_id)
    @test durations.bulk_per_second_unavailable_fraction == 1
end

@testset "Parent mixing uses categorical distributions by recipient" begin
    histories = handcrafted_histories()
    recipients, modes = parent_history_diagnostics(histories)
    @test recipients.id == 1:5
    @test ismissing(recipients.max_tv[1])
    @test recipients.chains_with_parent_draws[1] == 0
    @test recipients.max_tv[2] == 0.5
    @test (recipients.max_tv_seed_a[2], recipients.max_tv_seed_b[2]) == (11, 22)
    @test recipients.frozen_fraction[2] == 0
    @test recipients.max_tv[3] == 1
    @test recipients.frozen_fraction[3] == 1
    @test ismissing(recipients.frozen_fraction[4])
    @test ismissing(recipients.max_tv[5])
    @test recipients.chains_with_parent_draws[5] == 1
    chain_mode = only(row for row in eachrow(modes) if row.seed == 22 && row.id == 2)
    @test chain_mode.most_common_parent == 1
    @test chain_mode.mode_fraction == 0.75
    @test chain_mode.frozen == false
    tie = only(row for row in eachrow(modes) if row.seed == 11 && row.id == 5)
    @test tie.finite_infections == 3
    @test tie.parent_draws == 2
    @test tie.parent_unavailable_fraction ≈ 1 / 3
    @test tie.most_common_parent == 0
    @test tie.mode_fraction == 0.5
    sources = source_diagnostics(histories, 2.0)
    @test sources.source == [0,1,1,2]
    @test sources.recipient == [2,2,3,3]
    @test sources.lowest_chain_mean == [0.25,0.25,0,0]
    @test sources.highest_chain_mean == [0.75,0.75,1,1]
    @test all(==(:disagreeing_constants), sources.status[3:4])
    @test sources.bulk_per_second[1] ≈ sources.ess_bulk[1]/2
    @test source_diagnostics(histories, 2.0; min_frequency=0.8).recipient == [3,3]
    @test_throws ArgumentError source_diagnostics(histories, 2.0; min_frequency=0)
    pair = pair_draws(histories, 2, 3)
    @test pair.sweeps == [4:15, 4:15]
    @test pair.values[1][1,:] == [4,10,6,1,0,0]
    @test pair.values[2][1,:] == [7,16,9,1,1,0]
    @test_throws ArgumentError pair_draws(histories, 2, 2)
    @test_throws ErrorException pair_draws(histories, 1, 2)
    movement = history_movement(histories)
    @test movement.transitions == fill(11, 4)
    @test movement.comparable_dates == [24, 35, 22, 33]
    @test movement.changed_dates == [13, 24, 11, 22]
    @test movement.change_fraction[3] == 0.5
    @test all(iszero, movement.unchanged_sweeps)
    histories[1].infection .= NaN
    @test isempty(source_diagnostics(histories, 2.0))
    histories[1].removal .= 1.0
    none = history_movement(histories[1:1])
    @test ismissing(none.change_fraction[1]) && ismissing(none.unchanged_sweep_fraction[1])
    @test none.change_fraction[2] == 0 && none.unchanged_sweep_fraction[2] == 1
end

function write_history_fixture(folder, histories, sampling_seconds)
    mkpath(folder)
    open(joinpath(folder, "settings.toml"), "w") do io
        TOML.print(io, Dict("model" => "tn", "seeds" => [h.seed for h in histories],
                            "warmup" => 3, "total" => 15, "attempts" => 10))
    end
    write(joinpath(folder, "status.txt"), "complete\n")
    write(joinpath(folder, "schema.csv"), "quantity,role\nx,sampled\n")
    for h in histories
        write(joinpath(folder, "initial-$(h.seed).csv"), "quantity,value\nx,1\n")
        write(joinpath(folder, "time-$(h.seed).csv"),
              "phase,seconds\ninitialization,1\nwarmup,1\nsampling,$sampling_seconds\n")
        write(joinpath(folder, "chunks-$(h.seed).csv"), "sweep,seconds\n3,1\n15,1\n")
        serialize(joinpath(folder, "history-$(h.seed).jls"), h)
    end
    return folder
end

@testset "An unavailable time budget clears a previous comparison" begin
    mktempdir() do root
        histories = handcrafted_histories()
        a = write_history_fixture(joinpath(root, "a"), histories, 1)
        b = write_history_fixture(joinpath(root, "b"), histories, 2)
        history_budgets(root, [a,b])
        result() = CSV.read(joinpath(root,"history_budgets.csv"), DataFrame)
        @test size(result(), 1) == 20
        for h in histories
            write(joinpath(b, "chunks-$(h.seed).csv"), "sweep,seconds\n3,1\n15,2\n")
        end
        @test_logs (:warn, r"No common history budget") history_budgets(root, [a,b])
        @test isempty(result()) && :max_tv in propertynames(result())
    end
end

@testset "History output keeps duplicate variant names separate" begin
    mktempdir() do root
        histories = handcrafted_histories()
        a = write_history_fixture(joinpath(root, "a", "linked"), histories, 1)
        b = write_history_fixture(joinpath(root, "b", "linked"), histories, 2)
        @test all(isequal(saved, expected) for (saved, expected) in
                  zip(read_histories(run_info(a)), histories))
        output = joinpath(root, "summary")
        summarize_histories(output, [a, b])
        read_table(name) = CSV.read(joinpath(output, "$name.csv"), DataFrame; missingstring="NA")
        dates = read_table("history_diagnostics")
        @test dates.variant == fill("linked", 40)
        @test dates.run_directory == [fill(a, 20); fill(b, 20)]
        @test dates.first_sweep == fill(4, 40)
        @test dates.last_sweep == fill(15, 40)
        @test dates.sampling_seconds == [fill(2.0, 20); fill(4.0, 20)]
        rates = dates.bulk_per_second[(dates.kind .== "infection_time") .& (dates.id .== 3)]
        @test rates[1] ≈ 2 * rates[2]
        @test size(read_table("history_summary"), 1) == 8
        @test size(read_table("parent_diagnostics"), 1) == 10
        @test size(read_table("parent_modes"), 1) == 20
        @test size(read_table("source_diagnostics"), 1) == 8
        @test size(read_table("history_movement"), 1) == 8

        broken = merge(first(histories), (; first_sweep=3))
        serialize(joinpath(a, "history-11.jls"), broken)
        @test_throws ErrorException read_histories(run_info(a))
    end
end
