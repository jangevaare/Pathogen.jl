@testset "Tree with only initial or missing times" begin
  events = Events{SEIR}([-Inf, NaN], [-Inf, NaN], [NaN, NaN])
  network = TransmissionNetwork([State_I, State_S])
  for time in (-Inf, -1.5, 3.0)
    observations = [time, NaN]
    @test Pathogen._tree_start_time(events, observations) == (isfinite(time) ? time : 0.0)
    tree, leaves = generate(Tree, events, observations, network)
    @test leaves[1] in keys(tree.nodes)
    @test leaves[2] === nothing
    @test all(b -> b.length == 0.0, values(tree.branches))
  end
  tree, leaves = generate(Tree, Events{SI}(2), fill(NaN, 2), TransmissionNetwork(2))
  @test length(tree.nodes) == 1
  @test all(leaf -> leaf === nothing, leaves)
  dated = Events{SEIR}([-Inf, 3.0], [-Inf, 4.0], [1.5, NaN])
  @test Pathogen._tree_start_time(dated, [1.0, 5.0]) == minimum(dated) == 1.5
end

@testset "Matrix conversion preserves dimensions" begin
  column = [1.0, 2.0]
  pair = [1.0 3.0; 2.0 4.0]
  for x in (Events{SI}(column), EventObservations{SI}(column))
    matrix = convert(Matrix{Float64}, x)
    @test matrix isa Matrix{Float64}
    @test size(matrix) == (2, 1)
    @test vec(matrix) == convert(Vector{Float64}, x) == column
  end
  for x in (Events{SIR}(pair), EventObservations{SIR}(pair))
    @test convert(Matrix{Float64}, x) == pair
  end
  for (s, times) in ((SI, reshape(column, :, 1)), (SIR, pair))
    x = EventObservations{s}(times, [nothing, nothing])
    @test convert(Matrix{Float64}, x) == times
    @test x.seq == [nothing, nothing]
    @test_throws ErrorException EventObservations{s}(times, [nothing])
  end
  a, b = Events{SI}(column), Events{SI}([3.0, 4.0])
  @test size(convert(Matrix{Float64}, Events{SI}[])) == (0, 0)
  @test convert(Matrix{Float64}, [a]) isa Matrix{Float64}
  @test convert(Matrix{Float64}, [a]) == [1.0 2.0]
  @test convert(Matrix{Float64}, [a, b]) == [1.0 2.0; 3.0 4.0]
  @test_throws DimensionMismatch convert(Matrix{Float64}, [a, Events{SI}([1.0])])
end

@testset "Risk parameters and priors keep their concrete type and order" begin
  for (model, count) in ((SI, 4), (SIR, 5), (SEI, 5), (SEIR, 6))
    groups = [[Float64(i)] for i in 1:count]
    groups[2] = Float64[]
    groups[3] = [3.0, 3.5]
    params = RiskParameters{model}(groups...)
    priors = RiskPriors{model}(([Uniform() for _ in group] for group in groups)...)
    for x in (params, priors)
      duplicate = copy(x)
      @test duplicate isa typeof(x)
      @test duplicate.sparks !== x.sparks
      @test duplicate.sparks == x.sparks
      @test length(duplicate) == count
      @test_throws BoundsError x[0]
      @test_throws BoundsError x[count + 1]
    end
    flat = reduce(vcat, groups)
    @test convert(Vector{Float64}, params) == flat
    rebuilt = Pathogen._like(params, flat .+ 1)
    @test convert(Vector{Float64}, rebuilt) == flat .+ 1
    @test isnothing(rebuilt.latency) == (model in (SI, SIR))
    @test isnothing(rebuilt.removal) == (model in (SI, SEI))
    @test_throws DimensionMismatch Pathogen._like(params, flat[2:end])
    @test_throws DimensionMismatch Pathogen._like(params, [flat; 1.0])
  end
  empty = RiskParameters{SI}(nothing, nothing, nothing, nothing)
  @test length(copy(empty)) == 0
  @test convert(Vector{Float64}, empty) == Float64[]
  @test Pathogen._like(empty, Float64[]) === empty
end
