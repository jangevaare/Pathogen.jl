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
