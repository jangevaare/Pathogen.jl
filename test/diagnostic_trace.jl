@testset "Faceted diagnostic traces" begin
  draws = (
    names=["ϵ₁", "mean_infection_time", "initial_count", "infection_time_1", "absent"],
    roles=[:prior_only, :sampled, :structural, :initial, :sampled],
    chains=[17, 42],
    sweeps=[1:5, 2:8],
    values=[
      Union{Missing, Float64}[
        1 10      2 missing missing
        2 11      2 missing missing
        3 missing 2 missing missing
        4 13      2 missing missing
        5 14      2 missing missing
      ],
      Union{Missing, Float64}[
        6 100 2 missing missing
        7 101 2 missing missing
        8 102 2 missing missing
        9 103 2 missing missing
        10 104 2 missing missing
        11 105 2 missing missing
        12 106 2 missing missing
      ],
    ],
  )
  series(trace) = Pathogen.RecipesBase.apply_recipe(Dict{Symbol, Any}(), trace)
  attribute(recipe, key) = recipe.plotattributes[key]

  recipes = series(Pathogen.diagnostic_trace(draws; warmup=2, thin=2))
  @test length(recipes) == 6
  @test [attribute(recipe, :subplot) for recipe in recipes] == [1, 1, 1, 2, 2, 2]
  @test [attribute(recipes[i], :seriescolor) for i in [1, 2, 4, 5]] == [1, 2, 1, 2]
  @test attribute(recipes[1], :title) == "ϵ₁ (prior only)"
  @test attribute(recipes[4], :title) == "mean infection time"
  @test attribute(recipes[1], :link) == :x
  @test [attribute(recipe, :label) for recipe in recipes] ==
    ["Chain 17", "Chain 42", "End of warmup", "", "", ""]
  @test recipes[1].args == (1:2:5, [1.0, 3.0, 5.0])
  @test recipes[2].args == (2:2:8, [6.0, 8.0, 10.0, 12.0])
  @test isequal(recipes[4].args, (1:2:5, [10.0, NaN, 14.0]))
  @test attribute(recipes[3], :seriestype) == :vline
  @test attribute(recipes[6], :title) == "mean infection time"
  @test attribute(recipes[6], :legend) == false
  @test attribute(recipes[6], :linestyle) == :dash
  @test recipes[3].args == recipes[6].args == ([2.5],)

  selected = series(Pathogen.diagnostic_trace(draws;
    quantities=(:mean_infection_time, "initial_count", :infection_time_1, "absent")))
  @test length(selected) == 8
  @test [attribute(selected[i], :title) for i in 1:2:8] == [
    "mean infection time",
    "initial count (structural)",
    "infection time 1 (initial) (no finite plotted draws)",
    "absent (no finite plotted draws)",
  ]
  @test all(isnan, selected[end].args[2])

  missing_first = series(Pathogen.diagnostic_trace(draws; quantities=(:absent, :ϵ₁)))
  @test [attribute(recipe, :label) for recipe in missing_first] ==
    ["", "", "Chain 17", "Chain 42"]

  retained = (names=draws.names, roles=draws.roles, chains=draws.chains,
    sweeps=[3:5, 3:8], values=[draws.values[1][3:end, :], draws.values[2][2:end, :]])
  after_warmup = series(Pathogen.diagnostic_trace(retained;
    warmup=2, thin=2, quantities="mean_infection_time"))
  @test length(after_warmup) == 2
  @test isequal(after_warmup[1].args, (3:2:5, [NaN, 14.0]))

  @test_throws ArgumentError Pathogen.diagnostic_trace(draws; quantities=(:unknown,))
  @test_throws ArgumentError Pathogen.diagnostic_trace(draws; quantities=())
  @test_throws ArgumentError Pathogen.diagnostic_trace(draws; thin=0)
  @test_throws ArgumentError Pathogen.diagnostic_trace(draws; warmup=-1)
end

@testset "Constant parent traces show the possible zero and one" begin
  draws = (names=["parent_0_to_2", "parent_1_to_2", "date"],
    roles=fill(:sampled,3), chains=[1], sweeps=[1:3],
    values=[hcat(ones(3),zeros(3),[-Inf, NaN, Inf])])
  trace = diagnostic_trace(draws; warmup=1)
  recipes = Pathogen.RecipesBase.apply_recipe(Dict{Symbol, Any}(), trace)
  @test length(recipes) == 4
  @test recipes[1].plotattributes[:title] == "Outside source for 2"
  @test recipes[3].plotattributes[:title] == "Source 1 for 2"
  for i in 1:4
    @test recipes[i].plotattributes[:ylims] == (-0.05, 1.05)
    @test recipes[i].plotattributes[:yticks] == [0, 1]
  end
  dates = diagnostic_trace(draws; quantities="date")
  @test !dates.has_finite_draws[1]
  @test all(isnan, first(Pathogen.RecipesBase.apply_recipe(Dict{Symbol, Any}(), dates)).args[2])
  draws.values[1][2,1] = 4.0
  custom = diagnostic_trace(draws; quantities="parent_0_to_2", thin=2)
  @test !haskey(first(Pathogen.RecipesBase.apply_recipe(Dict{Symbol, Any}(), custom)).plotattributes,
                :ylims)
end
