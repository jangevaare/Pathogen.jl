@testset "A local rate uses only the declared inputs" begin
  pop = Population(DataFrame(value=[0.2,0.3,0.4]))
  states = [:I, :S, :I]
  par = (distance=2.0, other=1.0)
  calls = Ref(0)
  kernel = function(p, roster, i, j, s, period)
    calls[] += 1
    @test keys(p) == (:distance,)
    return p.distance * roster.risks.value[j] * (s[j] == :I ? period : 0.0)
  end
  rate = LocalRate(kernel; parameters=(:distance,), cache=2)
  cached = Pathogen._cache_rate(rate)
  value(p=par, period=1, i=2, j=1) = cached(p,pop,i,j,states,period)
  @test value() == value(merge(par,(other=0.5,))) == 0.4
  @test calls[] == 1
  states[1] = :S
  @test value() == 0
  states[1] = :I
  @test value(par,2) == 0.8
  @test length(cached.f.cache.values) == 2
  @test value() == 0.4
  @test calls[] == 4
  @test value(merge(par,(distance=3.0,))) ≈ 0.6
  @test value() == 0.4
  @test calls[] == 6
  @test Pathogen._cache_rate(rate)(par,pop,2,1,states,1) == 0.4
  @test calls[] == 7
  bytype = LocalRate((q,pop,i,s,k)->(q.x isa Int ? 0.0 : 1.0); parameters=:x, cache=1)
  typed = Pathogen._cache_rate(bytype)
  @test typed((x=1,),pop,2,states,1) == 0.0
  @test typed((x=1.,),pop,2,states,1) == 1.0

  sign_rate = LocalRate((q,pop,i,s,k)->signbit(q.x) ? 1.0 : 0.0;parameters=:x,cache=1)
  cached_sign = Pathogen._cache_rate(sign_rate)
  positive_nan = reinterpret(Float64,0x7ff8000000000000)
  negative_nan = reinterpret(Float64,0xfff8000000000000)
  @test isequal(positive_nan,negative_nan)
  @test cached_sign((x=positive_nan,),pop,2,states,1) == 0.0
  @test cached_sign((x=negative_nan,),pop,2,states,1) == 1.0
  @test cached_sign((x=positive_nan,),pop,2,states,1) == 0.0
  @test_throws ArgumentError LocalRate(kernel; cache=5)
  @test_throws ArgumentError LocalRate(kernel; cache=-1, parameters=())
  @test_throws ArgumentError LocalRate(kernel; parameters=(:distance,:distance))
  @test_throws ArgumentError value((distance=[1.0],))
  wrong = LocalRate((p,pop,i,s,k)->s[3] == :I ? 0.2 : 0.0; parameters=())
  @test_throws ArgumentError wrong(par,pop,2,states,1)
end

@testset "Caching is limited to one replay, simulation or chain" begin
  pop = Population(DataFrame(value=[0.2,0.3]))
  calls = Ref(0)
  function feature(p, data, i, j, s, k)
    calls[] += 1
    @test s === k === nothing
    return data.risks.value[j]
  end
  rate = LocalRate(feature; parameters=(), states=false, period=false, cache=10)
  model = EpidemicModel(ILM,DiseaseGraph(:SIS),pop,[:I,:S],(0.,5.),
      (acquire=SourceRates(0.1,rate),recover=0.5);changes=[1.5])
  h = History(model.graph,model.initial,model.window,[
      Event(1,2,:acquire,1.),Event(2,2,:recover,2.),Event(3,2,:acquire,3.)])
  w = LikelihoodWorkspace(model)
  first = replay(model,h;workspace=w,incremental=true)
  cached_calls = calls[]
  @test rate.f.cache === nothing
  calls[] = 0
  @test first ≈ replay(model,h)
  @test cached_calls < calls[]
  pop.risks.value[1] = 0.9
  second = replay(model,h;workspace=w,incremental=true)
  @test second ≈ replay(model,h)
  @test !isapprox(first,second)
  rng = StableRNG(730)
  sim = simulate!(rng,Simulation(model))
  @test isfinite(sum(replay(model,sim.history)))
  fit = MCMC(model;hidden=[2])
  start!(rng,fit,2;history=h)
  iterate!(rng,fit,3;moves=(ShiftEventTime(.3),))
  for mc in fit.markov_chains
    @test mc.current.score ≈ replay(fit,mc.current)
  end
  @test rate.f.cache === nothing
end
