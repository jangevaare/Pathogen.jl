@testset "Dense computations preserve continuous event times" begin
  rng = StableRNG(238)
  n = 7
  pop = Population(DataFrame(id=1:n))
  K = rand(rng,n,n)
  K[diagind(K)] .= 0.0
  initial = [:S,:S,:S,:I,:I,:I,:S]
  t = (0.0,5.0)
  graph = DiseaseGraph(:SEIRS)
  rate = RateFormula(:contact)
  function fixture(W,convention)
    rates = (acquire=SourceRates(RateFormula(:spark)*collect(1:n),rate*W),
             progress=1.0, recover=2.0, wane=0.8)
    return EpidemicModel(TNILM,graph,pop,initial,t,rates; conditioning=convention,
                         changes=[0.2,0.8,1.1])
  end
  p = (contact=0.33,spark=0.2)
  events = [Event(1,2,:acquire,.18), Event(2,1,:acquire,.2),
            Event(3,1,:progress,.2001), Event(4,2,:progress,.27),
            Event(5,1,:recover,.4),Event(6,1,:wane,.6),
            Event(7,4,:recover,.75), Event(8,1,:acquire,.8000001),
            Event(9,1,:progress,1.),Event(10,2,:recover,2.9),
            Event(11,5,:recover,4.4)]
  h = History(graph,initial,t,events)
  for convention in (:legacy,:fixed)
    m = fixture(K,convention)
    links = sample_sources(rng,m,h,p)
    target = replay(m,h,p;sources=links)
    generic = prepare_rates(m,h;sources=links,backend=:table)
    @test generic(p) ≈ sum(target)
    @test all(==(:table),generic.backends)
    for backend in (:auto,:events,:blocks), size in (1,3,20)
      # At most two matrix columns per batch, including an incomplete tail.
      budget = 2*4*n*8+3*sizeof(Int)*size
      plan = prepare_rates(m,h;backend=backend,sources=links,blocksize=size,maxbytes=budget)
      @test plan(p) ≈ sum(target)
      @test plan.exposure ≈ generic.exposure
      @test plan.mixed ≈ generic.mixed
      @test (backend === :blocks ? :blocks : :events) in plan.backends
      @test :durations in plan.backends
    end
    for backend in (:auto,:events,:blocks)
      empty = History(graph,initial,t)
      plan = prepare_rates(m,empty;backend=backend)
      @test plan(p) ≈ replay(m,empty,p;sources=Transmission[]).epidemic
    end
    tiny = prepare_rates(m,h;backend=:blocks,maxbytes=0)
    @test :table in tiny.backends
    @test tiny(p) ≈ target.epidemic
    for W in (sparse(K),K+I)
      other = fixture(W,convention)
      plan = prepare_rates(other,h;backend=:blocks)
      @test :table in plan.backends
      @test plan(p) ≈ target.epidemic
    end
  end
  m = fixture(K,:fixed)
  @test_throws ArgumentError prepare_rates(m,h;backend=:unknown)
  @test_throws ArgumentError prepare_rates(m,h;backend=:blocks,blocksize=0)
  @test_throws ArgumentError prepare_rates(m,h;maxbytes=-2)

  # On removing a dominant exposure, a rounded difference can look
  # exactly zero. Fall back to fresh sums for the remaining neighbour.
  g = DiseaseGraph(:SIS)
  W = zeros(3,3)
  W[1,3], W[2,3] = 1.e21, 1.
  m2 = EpidemicModel(ILM,g,Population(DataFrame(id=1:3)),[:I,:I,:S],t,
                     (acquire=SourceRates(0.0,rate*W),recover=0.2))
  h2 = History(g,m2.initial,t,[Event(1,1,:recover,1.e-22),Event(2,3,:acquire,1.)])
  for backend in (:events,:blocks)
    plan = prepare_rates(m2,h2;backend=backend)
    @test :table in plan.backends
    @test plan(p) ≈ replay(m2,h2,p).epidemic
  end
end
