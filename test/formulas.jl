@testset "Rate checks retain the full finite nonnegative range" begin
  for rate in (-0.0,0.0,nextfloat(0.),floatmin(Float64),floatmax(Float64))
    @test Pathogen._checked_rate(rate) === rate
  end
  for rate in (-Inf,Inf,NaN,-nextfloat(0.),big"1e-500")
    @test_throws DomainError Pathogen._checked_rate(rate)
  end
end

@testset "Rate formulas use the same rates as direct callbacks" begin
  rng = StableRNG(1021)
  pop = Population(DataFrame(id=1:3))
  W = [0.0 0.8 0.0; 0.0 0.0 1.0; 0.1 0.5 0.0]
  risk = [1.0,0.2,1.0]
  p = (beta=0.42, outside=0.2, recovery=0.65, scale=0.8)
  x, y = RateFormula(:beta), RateFormula(:outside)
  recovery = RateFormula(:recovery)
  graph = DiseaseGraph(:SIS)
  init = [:I, :S, :S]
  window = (0.0,4.0)
  model(rates) = EpidemicModel(ILM,graph,pop,init,window,rates;changes=[2.0])
  r = (acquire=SourceRates(y * risk, x * sparse(W)),recover=recovery^2 + 0.1)
  m = model(r)
  ref = model((acquire=SourceRates(p.outside .* risk, p.beta .* W),
               recover=p.recovery^2 + 0.1))
  @test collect(Pathogen._candidates(r.acquire, 3, init)) == [2]
  @test LikelihoodWorkspace(m).infectious === nothing
  @test Pathogen._reverse_support(r.acquire, 3) == [[2],[3],[1,2]]
  @test (x * (x + y) + 2.0y)(p,pop,1,init,1) ≈ p.beta*(p.beta+p.outside)+2p.outside
  @test (0.2 + y)(p,pop,1,2,init,1) ≈ p.outside+0.2
  @test (x^0)(p,pop,1,init,1) == 1.0
  @test_throws ArgumentError x^9
  @test_throws ArgumentError x * risk * risk
  @test_throws DomainError x * -0.1
  # A positive factor can be amplified by a later coefficient. Never
  # turn it into a structural zero during construction or evaluation.
  @test_throws DomainError (1.e-170 * x) * 1.e-154
  @test_throws DomainError x * (big"1e-500")
  @test_throws DomainError (x * [1.e-200])((beta=1.e-200,),pop,1,init,1)
  @test ((1.e-170 * x) * [1.e-154])((beta=1.e24,),pop,1,init,1) ≈ 1.e-300
  @test ((1.e-170 * x) * 0.0)((beta=1.e24,),pop,1,init,1) == 0.
  @test_throws DomainError (x+y)((beta=-0.1,outside=0.2),pop,1,init,1)
  @test_throws DimensionMismatch model((acquire=x * W, recover=1.0))
  @test_throws DimensionMismatch model((acquire=SourceRates(y,x * risk), recover=1.0))
  @test_throws DimensionMismatch model((acquire=SourceRates(y,x * W[1:2,:]), recover=1.0))

  h = History(graph,init,window,[Event(3,2,:acquire,1.0),Event(2,2,:recover,1.4),
     Event(4,2,:acquire,2.0),Event(1,3,:acquire,3.0)])
  @test replay(m,h,p) ≈ replay(ref,h)
  @test replay(m,h,p;incremental=true) ≈ replay(ref,h)
  @test source_probabilities(m,h,p) == source_probabilities(ref,h)
  history = simulate!(rng,Simulation(m,p)).history
  @test replay(m,history,p) ≈ replay(ref,history)

  kernel = LocalRate((q,pop,i,j,s,k)->q.scale*k*W[j,i];
                     parameters=(:scale,), states=false, cache=4)
  lazy = model((acquire=SourceRates(risk*y, x * kernel),recover=0.1 + recovery^2))
  direct = model((acquire=SourceRates(p.outside .* risk,
         (q,pop,i,j,s,k)->q.beta*q.scale*k*W[j,i]),recover=p.recovery^2+0.1))
  @test replay(lazy,h,p;incremental=true) ≈ replay(direct,h,p)
  @test replay(lazy,h,p) ≈ replay(direct,h,p)
end

@testset "Repeated formula terms share a bounded coefficient cache" begin
  calls = Ref(0)
  function coefficient(p,pop,i,states,period)
    calls[] += 1
    return signbit(p.x) ? 2.0 : 1.0
  end
  feature = LocalRate(coefficient;parameters=:x,states=false,period=false,cache=1)
  acquire = (RateFormula(:outside) + RateFormula(:inside)) * feature
  pop = Population(DataFrame(id=[1]))
  graph = DiseaseGraph(:SIS)
  model = EpidemicModel(ILM,graph,pop,[:S],(0.,2.),(acquire=acquire,recover=feature))
  h = History(graph,[:S],(0.,2.),[Event(1,1,:acquire,1.)])
  positive_nan = reinterpret(Float64,0x7ff8000000000000)
  negative_nan = reinterpret(Float64,0xfff8000000000000)
  p = (outside=.2, inside=.6, x=positive_nan)
  q = merge(p,(x=negative_nan,))

  cached = replay(model,h,p;incremental=true)
  @test calls[] == 1
  @test cached ≈ replay(model,h,p)
  calls[] = 0
  @test replay(model,h,q;incremental=true) ≈ replay(model,h,q)
  @test !isapprox(cached,replay(model,h,q))

  plan = prepare_rates(model,h,p)
  @test plan(p) ≈ cached.epidemic
  @test_throws ArgumentError plan(q)
  @test !Pathogen._same_coefficients((x=positive_nan,),q)
  @test prepare_rates(model,h,q)(q) ≈ replay(model,h,q).epidemic
end

@testset "Proposal support is independent of the states visited" begin
  pop = Population(DataFrame(id=[1]))
  rates = (infection=RateFormula(:beta),)
  rng = StableRNG(658)
  for initial in ([:I],[:S])
    m = ILM(pop,SI,rates;initial=initial,window=(0.,1.))
    h = History(m.graph,m.initial,m.window)
    fit = MCMC(m;parameters=(beta=.5,),priors=(beta=Uniform(-1.,1.),),fixed_paths=h)
    start!(rng,fit;history=h)
    invalid = (beta=-.5,)
    @test replay(m,h,invalid).prior == -Inf
    @test_throws DomainError simulate!(rng,Simulation(m,invalid))
    function probe(rng,target,point)
      @test isfinite(target(point))
      @test target([-.25]) == -Inf
      return point
    end
    iterate!(rng,fit,2;moves=(UpdateParameters(probe),UpdateParameters()))
    @test all(d -> d.parameters.beta >= 0 && d.score ≈ replay(fit,d),
              first(fit.markov_chains).draws)
  end
end

@testset "Formula terms keep their order across short and long sums" begin
  pop = Population(DataFrame(id=1:2))
  s = [:I,:S]
  p = (a=2.0^54,b=1.,c=3.)
  x,y,z = RateFormula(:a),RateFormula(:b),RateFormula(:c)
  # Adding the smaller terms first would change the rounded sum.
  individual = x + y*[1.,1.] + z + y
  pair = x + y*[1. 1.; 1. 1.] + z + y
  for extra in (0,1,4)
    f,g = individual,pair
    for _ in 1:extra
      f += y
      g += y
    end
    target = foldl(+,[p.a,p.b,p.c,p.b,fill(1.,extra)...];init=0.)
    @test f(p,pop,2,s,1) == target
    @test g(p,pop,2,1,s,1) == target
    # An exit can cancel a large term in the preceding accumulator.
    # Carry both the small contributions and its original residual.
    for sign in (-1.,1.)
      expected = 0.25 + sign*(5 + extra)
      sum0 = Pathogen._RateSum(-sign*p.a, 0.25)
      exact0 = Pathogen._ExactRate(-sign*p.a) + 1//4
      @test Pathogen._value(Pathogen._add_individual_exit(sum0,f,p,pop,2,s,1,sign)) == expected
      @test Pathogen._value(Pathogen._add_pair_exit(sum0,g,p,pop,2,1,s,1,sign)) == expected
      @test Pathogen._add_individual_exit(exact0,f,p,pop,2,s,1,sign) == expected
      @test Pathogen._add_pair_exit(exact0,g,p,pop,2,1,s,1,sign) == expected
    end
  end
end
