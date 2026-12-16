@testset "Re-exported distribution functions" begin
  @test Pathogen.probs === Pathogen.Distributions.probs
end

@testset "Trace plot input indices" begin
  recipe = Pathogen.RecipesBase.apply_recipe
  models = [JC69(0.1), JC69(0.3), JC69(0.5)]
  attrs = Dict{Symbol, Any}
  trace = which(recipe, (attrs, UnitRange{Int}, typeof(models)))
  curve = which(recipe, (attrs, Events{SI}, Vector{Float64}))
  @test typeintersect(trace.sig, curve.sig) === Union{}
  for (selection, expected) in ((2, [2]), (1:2, [1, 2]), ([3, 1], [3, 1]),
                                (Bool[true, false, true], [1, 3]), (Colon(), [1, 2, 3]))
    series = recipe(attrs(), selection, models)
    @test length(series) == 1
    indices, points = first(series).args
    @test collect(indices) == expected
    @test points == reshape([0.1, 0.3, 0.5][expected], :, 1)
  end
  @test_throws BoundsError recipe(attrs(), Bool[true, false], models)
  @test_throws ArgumentError recipe(attrs(), true, models)
  parameters = [RiskParameters{SI}([x], Int[], Int[], Int[]) for x in 1:3]
  @test convert(Matrix{Float64}, parameters) isa Matrix{Float64}
  @test size(convert(Matrix{Float64}, parameters[1:0])) == (0, 0)
  @test isempty(first(recipe(attrs(), falses(3), parameters)).args[2])
  @test first(recipe(attrs(), [3, 1], parameters)).plotattributes[:seriestype] == :path
  @test_throws DimensionMismatch convert(Matrix{Float64}, [parameters[1], RiskParameters{SI}([2, 3], Int[], Int[], Int[])])
end

@testset "Plot coordinates and histogram bins" begin
  recipe = Pathogen.RecipesBase.apply_recipe
  events = Events{SI}([0.5, 2.5, NaN])
  times = [0.0, 0.25, 2.0, 5.0]
  line = first(recipe(Dict{Symbol, Any}(), events, State_I, times))
  @test line.args == (times, [0, 0, 1, 2])
  @test_throws ArgumentError Pathogen._epidemic_curve(events, State_I, 3.0, 1.0)
  for (dist, expected) in ((TNDistribution(zeros(2), zeros(2, 2)), Float64[]),
                           (TNDistribution([1.0, 0.0], zeros(2, 2)), [0.0]),
                           (TNDistribution([1.0, 0.0], [0.0 1.0; 0.0 0.0]), [1.0, 0.0]))
    histogram = first(recipe(Dict{Symbol, Any}(), dist))
    @test histogram.args[1] == expected
    bins = histogram.plotattributes[:bins]
    @test first(bins) == -0.5
    @test length(bins) >= 2
    @test all(x -> x < last(bins), expected)
  end
end

@testset "Network plots group disjoint links of equal opacity" begin
  pop = Population(DataFrame(x=[1, 2, 3], y=[0.2, 0.4, 0.8]))
  weights = [0.0 0.25 0.75; 0.0 0.0 0.0; 0.25 0.0 0.0]
  paths = Pathogen._network_paths(TNDistribution(zeros(3), weights), pop)
  @test length(paths) == 2
  # NaN breaks prevent a line between the end of one link and the next.
  @test isequal(paths[0.25], ([1.0, 3.0, NaN, 2.0, 1.0, NaN],
                              [0.2, 0.8, NaN, 0.4, 0.2, NaN]))
  @test isequal(paths[0.75], ([3.0, 1.0, NaN], [0.8, 0.2, NaN]))
  @test isempty(Pathogen._network_paths(TNDistribution(zeros(3), zeros(3, 3)), pop))
  @test_throws DimensionMismatch Pathogen._network_paths(TNDistribution(zeros(2), zeros(2, 2)), pop)
end

@testset "State labels and plot colors" begin
  states = (State_S, State_E, State_I, State_R)
  codes = (0x01, 0x02, 0x04, 0x08)
  colors = (:purple, :lightblue4, :lightgreen, :yellow)
  for (state, code, label, color) in zip(states, codes, "SEIR", colors)
    @test UInt8(state) == code
    @test DiseaseState(code) === state
    @test convert(Char, state) === label
    @test sprint(show, state) == string(label)
    @test Pathogen._state_color(state) === color
  end
  @test_throws ArgumentError convert(Char, DiseaseState(0x00))
  @test_throws ArgumentError Pathogen._state_color(DiseaseState(0x03))

  # Confirm dispatch without requiring a plotting backend.
  recipe = Pathogen.RecipesBase.apply_recipe
  @test which(recipe, (Dict{Symbol, Any}, TNDistribution, Population)).module === Pathogen
end
