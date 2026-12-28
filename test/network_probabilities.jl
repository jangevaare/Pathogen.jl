@testset "Positive source support survives extreme prior scales" begin
  for scale in (1e-200, 1e200)
    prior = TransmissionNetworkPrior([scale], zeros(1,1))
    link = Transmission(EpisodeID(1,1), nothing)
    m = EpidemicModel(TNILM, DiseaseGraph(SI), Population(DataFrame(id=[1])),
        [:S], (0,1), (infection=SourceRates(scale, zeros(1,1)),); tnprior=prior)
    h = History(m.graph, m.initial, m.window, [Event(1,1,:infection,0.5)])
    @test replay(m,h; sources=[link]).source == 0.0
  end
end

@testset "A prior and a link frequency have different meanings" begin
  weights = [0 2; 5 0]
  prior = TransmissionNetworkPrior([1, 0], weights)
  @test prior.internal[1, 2] == 2
  @test prior.internal[2, 1] == 5
  @test_throws ArgumentError TransmissionNetworkPrior([-1, 1], weights)
  @test_throws DimensionMismatch TransmissionNetworkPrior([1], weights)
  a = TransmissionNetwork(2)
  b = TransmissionNetwork(2)
  a.internal[1, 2] = true
  b.external[2] = true
  frequencies = link_frequencies([a, a, b])
  @test frequencies.internal == [0 2/3; 0 0]
  @test frequencies.external == [0, 1/3]
  @test !(frequencies isa TransmissionNetworkPrior)
  @test_throws ArgumentError link_frequencies(TransmissionNetwork[])
end
