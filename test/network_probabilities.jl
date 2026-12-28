@testset "Positive source support survives extreme prior scales" begin
  for scale in (1e-200, 1e200)
    prior = TNPrior([scale], zeros(1,1))
    link = Transmission(EpisodeID(1,1), nothing)
    m = EpidemicModel(TNILM, DiseaseGraph(SI), Population(DataFrame(id=[1])),
        [:S], (0,1), (infection=SourceRates(scale, zeros(1,1)),); tnprior=prior)
    h = History(m.graph, m.initial, m.window, [Event(1,1,:infection,0.5)])
    @test replay(m,h; sources=[link]).source == 0.0
  end
end
