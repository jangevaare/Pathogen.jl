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

@testset "Parameter probes share spare capacity without replacing accepted rates" begin
  pop = Population(DataFrame(id=1:3))
  calls = Tuple{Float64,Int}[]
  function feature(p, pop, i, states, period)
    push!(calls,(p.x,i))
    return p.x*i
  end
  rate = LocalRate(feature;parameters=:x,states=false,period=false,cache=3)
  accepted = Ref{Any}((x=1.,))
  cached = Pathogen._cache_rate(rate,Pathogen._FeatureCaches(IdDict(),accepted))
  value(x,i) = cached((x=x,),pop,i,nothing,nothing)

  @test value(1.,1) == 1.
  @test value(1.,2) == 2.
  @test value(2.,1) == value(2.,1) == 2.
  @test value(3.,1) == 3.
  @test value(1.,1) == 1.
  @test value(1.,2) == 2.
  @test calls == [(1.,1),(1.,2),(2.,1),(3.,1)]

  accepted[] = (x=3.,)
  @test value(3.,1) == 3.
  @test length(calls) == 4
  @test value(2.,1) == 2.
  @test value(2.,2) == 4.
  @test value(3.,2) == 6.
  @test value(3.,3) == 9.
  @test value(1.,1) == 1.
  @test value(3.,1) == 3.
  @test length(calls) == 9
  @test length(cached.f.cache.current.values) == 3
  @test cached.f.cache.trial === nothing
end

@testset "Risk callbacks keep accepted rates across several log density probes" begin
  pop = Population(DataFrame(id=1:2))
  calls = Dict{Float64,Int}()
  function feature(p,pop,i,states,period)
    calls[p.x] = get(calls,p.x,0) + 1
    return p.x
  end
  rate = LocalRate(feature;parameters=:x,states=false,period=false,cache=2)
  recovery = LocalRate((p,pop,i,s,k) -> p.y; parameters=:y)
  model = EpidemicModel(ILM,DiseaseGraph(:SIS),pop,[:I,:S],(0.,1.),
                        (acquire=rate,recover=recovery))
  h = History(model.graph,model.initial,model.window)
  rng = StableRNG(46)
  fit = MCMC(model;parameters=(x=.2,y=.5),priors=(x=Uniform(0.,1.),y=Uniform(0.,1.)))
  start!(rng,fit;history=h)
  empty!(calls)
  probe = UpdateParameters() do rng, target, current
    score = target(current)
    # An unchanged parameter vector already has a score. Vary recovery
    # to force a real probe at the accepted acquisition rate.
    @test target([.2,.6]) ≈ score - .1
    before = calls[first(current)]
    @test isfinite(target([.4,.5]))
    @test isfinite(target([.6,.5]))
    @test target([.2,.4]) ≈ score + .1
    @test target(current) == score
    @test calls[first(current)] == before
    return current
  end
  iterate!(rng,fit,2;moves=(probe,))
  @test calls == Dict(.2=>1,.4=>2,.6=>2)
  @test first(fit.markov_chains).current.score ≈ replay(fit,first(fit.markov_chains).current)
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
  fit = MCMC(model;fixed_paths=Dict(1=>Event[]))
  start!(rng,fit,2;history=h)
  iterate!(rng,fit,3;moves=(ShiftEventTime(.3),))
  for mc in fit.markov_chains
    @test mc.current.score ≈ replay(fit,mc.current)
  end
  @test rate.f.cache === nothing
end
