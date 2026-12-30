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

@testset "Source weights belong to the current acquisition" begin
  g = DiseaseGraph([:S, :early, :late],
    [Transition(:acquire, :S, :early; acquisition=true),
     Transition(:progress, :early, :late),
     Transition(:recover, :late, :S)]; infectious=[:early, :late])
  prior = TransmissionNetworkPrior([1., 0., 1.], [0 2 0; 1 0 1; 0 1 0])
  m = EpidemicModel(TNILM, g, Population(DataFrame(id=1:3)), [:late, :S, :S], (0, 6),
    (acquire=SourceRates(1., ones(3,3)), progress=1., recover=1.); tnprior=prior)
  h = History(g, m.initial, m.window, [Event(8,2,:acquire,1), Event(4,3,:acquire,2),
              Event(9,1,:recover,3), Event(3,2,:progress,4), Event(2,1,:acquire,5)])
  a, b, c = EpisodeID(2,8), EpisodeID(3,4), EpisodeID(1,2)
  probabilities = source_probabilities(m, h)
  @test probabilities[a] == Dict(EpisodeID(1,0) => 1.0)
  @test probabilities[b] == probabilities[c] == Dict(nothing => 0.5, a => 0.5)
  @test probabilities[b] !== probabilities[c]
  links = sample_sources(StableRNG(42), m, h)
  @test first(links).source == EpisodeID(1,0)
  @test Pathogen._source_score(m, h, (;), links) ≈ -2log(2)
  fixed = Pathogen._try_draw_sources(StableRNG(17), m, h, (;), links)
  @test fixed.links == links
  @test fixed.term == fixed.retained_term ≈ -2log(2)
  # A joint sum may still need every alternative after traversal.
  alternatives = []
  save(child, logs) = (push!(alternatives, logs); true)
  @test Pathogen._source_score(m, h, (;), Transmission[]; integrate=save) == 0
  @test length.(alternatives) == [1, 2, 2]
  @test alternatives[2] !== alternatives[3]
end

@testset "Direct origin draws preserve very small and very large competing rates" begin
  pop = Population(DataFrame(id=1:3))
  rng, reference = StableRNG(711), StableRNG(711)
  for scale in (nextfloat(0.), 1., floatmax(Float64))
    # Both the sum at the upper limit and a threshold computed directly
    # at the lower limit would lose information.
    m = TNILM(pop, SI(SourceRates(scale,fill(scale,3,3)));
              initial=[:I,:I,:S], window=(0.,1.))
    h = History(m,[Event(17,3,:S=>:I,0.25)])
    expected = (nothing, EpisodeID(1,0), EpisodeID(2,0))
    for _ in 1:25
      draw = Pathogen._try_draw_sources(rng,m,h,(;))
      @test only(draw.links).source === expected[1+floor(Int,3 * rand(reference))]
      @test draw.term ≈ -log(3)
      @test draw.term ≈ Pathogen._source_score(m,h,(;),draw.links)
    end
  end
  @test rand(rng) == rand(reference)
end

@testset "A retained rare source keeps a finite log score" begin
  lo,hi = nextfloat(0.),floatmax(Float64)
  pop = Population(DataFrame(id=1:2))
  m = TNILM(pop,SI(SourceRates(lo,[0. hi; 0. 0.]));initial=[:I,:S],window=(0.,1.))
  h = History(m,[Event(19,2,:S=>:I,0.5)])
  child = EpisodeID(2,19)
  links = [Transmission(child,nothing)]
  by_person = zeros(2)
  @test Pathogen._source_score(m,h,(;),links,by_person) ≈ log(lo)-log(hi)
  @test by_person[2] ≈ log(lo)-log(hi)
  @test Pathogen._source_score(m,h,(;),[Transmission(child,EpisodeID(1,0))]) == 0.
  @test Pathogen._source_score(m,h,(;),[Transmission(child,EpisodeID(1,1))]) == -Inf
end

@testset "Direct source probabilities use the same units throughout a draw" begin
  rng = StableRNG(812)
  lo,hi = nextfloat(0.),floatmax()
  for v in ([0.1,0.2,0.3], [lo,2lo,4lo], [hi,hi,hi/4],
            [lo,hi], [lo,2.,3.], [1.e-300,1.e-300,3.e-300])
    rates = [i => x for (i,x) in enumerate(v)]
    scale,total = Pathogen._rate_scale(rates)
    expected = Float64.(log.(BigFloat.(v) ./ sum(BigFloat,v)))
    score = [Pathogen._rate_logprob(x,scale,total) for x in v]
    @test all(isfinite,score)
    @test score ≈ expected atol=5.e-13
    @test sum(exp,score) ≈ 1. atol=1.e-14
    i,lp = Pathogen._draw_rate_origin(rng,rates)
    @test lp == score[i]
    for u in (0.,prevfloat(0.5),0.5,nextfloat(0.5),prevfloat(1.))
      @test Pathogen._rate_origin(rates,u,scale,total) == Pathogen._exact_rate_origin(rates,u)
    end
  end
end

@testset "Rounding a threshold can cross several small competing rates" begin
  v = [1.5; fill(5 * 2.0^-55,8); nextfloat(0.)]
  rates = [i => x for (i,x) in enumerate(v)]
  # The threshold falls within the sixth small term. Rounding the
  # total before subtracting can carry us past the end of the list.
  u = 1. - eps()
  selected = Pathogen._rate_origin(rates,u,Pathogen._rate_scale(rates)...)
  @test first(selected) == 7
  @test Pathogen._rate_origin([1 => 1.,2 => 1.],0.5,1.,2.) == (2 => 1.)
end
