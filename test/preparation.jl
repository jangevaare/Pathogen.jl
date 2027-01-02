@testset "Prepared risks preserve the full event and assignment terms" begin
  graph = DiseaseGraph(:SIS)
  t = (1., 6.)
  initial = [:I,:S,:S]
  pop = Population(DataFrame(x=[2.,1.,0.5]))
  W = [0. 0.7 0.0; 0.4 0.0 0.2; 0.2 0.5 0.0]
  h = History(graph, initial, t, [
    Event(1,2,:acquire,2.5), Event(2,1,:recover,3.), Event(3,1,:acquire,4.0)])
  links = [Transmission(EpisodeID(2,1),EpisodeID(1,0)),
           Transmission(EpisodeID(1,3),EpisodeID(2,1))]
  prior = TransmissionNetworkPrior([0.3,0.7,1.0], [0.0 0.6 0.4; 0.9 0.0 0.2; 0.2 0.2 0.0])
  x, y = RateFormula(:x), RateFormula(:y)
  factor = LocalRate((q,pop,i,s,k)->pop.risks.x[i] * k * q.range;
                     parameters=(:range,), cache=10, states=false)
  rates = (acquire=SourceRates(x*factor+x*y, y * sparse(W)),recover=0.15+0.5*x^2)
  p = (x=0.2,y=1.15,range=0.5)
  for convention in (:first_event,:fixed), net in (nothing,prior)
    m = EpidemicModel(TNILM,graph,pop,initial,t,rates;changes=[2.,2.5,4.5],
                      conditioning=convention, tnprior=net)
    joint = prepare_rates(m,h,p;sources=links)
    marginal = prepare_rates(m,h,p)
    for q in (p,merge(p,(x=0.5,y=0.05)))
      s = replay(m,h,q;sources=links)
      @test joint(q) ≈ s.epidemic+s.source
      @test marginal(q) ≈ s.epidemic
      value, deriv = rate_gradient(joint,q)
      @test value ≈ sum(s)
      @test keys(deriv) == (:x,:y)
      for k in keys(deriv)
        density(d) = sum(replay(m,h,merge(q,NamedTuple{(k,)}((getproperty(q,k)+d,)));sources=links))
        @test getproperty(deriv,k) ≈ (density(1.e-5)-density(-1.e-5))/2.e-5 rtol=1.e-7
      end
    end
    @test_throws ArgumentError joint(merge(p,(range=0.8,)))
    @test_throws DomainError joint(merge(p,(x=0.0,)))
    @test_throws ArgumentError prepare_rates(m,h,p;sources=links[1:1])
    @test_throws ArgumentError prepare_rates(m,h,p;sources=[links[2],links[2]])
    @test_throws ArgumentError prepare_rates(m,h,p;sources=[
      links[1],Transmission(EpisodeID(1,3),EpisodeID(2,0))])
    empty = History(graph,initial,t,Event[])
    @test prepare_rates(m,empty,p;sources=Transmission[])(p) ≈
          replay(m,empty,p;sources=Transmission[]).epidemic
  end

  function model(r)
    EpidemicModel(ILM,graph,pop,initial,t,(acquire=r,recover=0.3))
  end
  @testset "Independent hand calculation" begin
    # The third person stays susceptible throughout.
    m = model(x)
    plan = prepare_rates(m,h)
    @test plan(p) ≈ 2log(p.x)+log(0.3)-p.x*(2*1.5+0.5+2*1+2)-0.3*(1.5+2*0.5+1+4)
    @test rate_gradient(plan,p).gradient.x ≈ 2/p.x - 7.5
    @test isempty(plan.signs)
    @test occursin("(:x,)", sprint(show,plan))
    ties = History(graph,initial,t,[Event(1,2,:acquire,2.),Event(2,3,:acquire,2.)];ties=:course)
    @test_throws ArgumentError prepare_rates(m,ties,p)
  end

  @testset "Factored and total-only rates" begin
    for r in (SourceRates(0.05,FactorizedRates(x+0.2,y+x)),
              SourceRates(0.15,FactorizedRates(x+0.2,x+0.3)),
              SourceRates(x, y), 0.1, x^2, x*(1.0+y) + x*pop.risks.x)
      m = model(r)
      @test prepare_rates(m,h,p)(p) ≈ replay(m,h,p).epidemic
    end
    m = model(x*pop.risks.x)
    plan = prepare_rates(m,h,p)
    expected = replay(m,h,p).epidemic
    pop.risks.x[3] = 0.8
    @test plan(p) ≈ expected
    @test !isapprox(prepare_rates(m,h,p)(p),expected)
    @test_throws ArgumentError prepare_rates(m,h,p;sources=links)
    @test_throws ArgumentError prepare_rates(model((p,pop,i,s,k)->0.2),h,p)
    @test_throws ArgumentError prepare_rates(model(x*LocalRate((q,pop,i,s,k)->q.x;
                                                               parameters=:x)),h,p)
    @test_throws ArgumentError prepare_rates(model(0.0),h,p)
    @test_throws ArgumentError prepare_rates(model(SourceRates(0.,x*W;candidates=[Int[],Int[],Int[]])),h,p)
  end
end

@testset "Use source support before normalization" begin
  g,t = DiseaseGraph(:SIS), (0.,2.)
  pop = Population(DataFrame(id=1:2))
  h = History(g,[:I,:S],t,[Event(1,2,:acquire,0.5)])
  links = [Transmission(EpisodeID(2,1),EpisodeID(1,0))]
  # The prior allows only external infection for person 2. All
  # positive pressure for this acquisition comes from person 1.
  outside = TransmissionNetworkPrior(ones(2),zeros(2,2))
  rates = (acquire=SourceRates(0.,RateFormula(:x)*ones(2,2)),recover=0.1)
  m = EpidemicModel(TNILM,g,pop,h.initial,t,rates;tnprior=outside)
  @test_throws ArgumentError prepare_rates(m,h)
  # The weighted rate overflows or underflows when multiplied directly.
  for (v,w) in ((1.e25,1.e300),(1.e-30,1.e-300))
    prior = TransmissionNetworkPrior(zeros(2),[0.0 w;0.0 0.0])
    rates = (acquire=SourceRates(0.,RateFormula(:x)*[0.0 v;0.0 0.0]),recover=0.1)
    model = EpidemicModel(TNILM,g,pop,h.initial,t,rates;tnprior=prior)
    p = (x=1/v,)
    exact = replay(model,h,p;sources=links)
    @test exact.source == 0.
    @test isapprox(prepare_rates(model,h)(p),exact.epidemic;atol=1.e-11)
    @test isapprox(prepare_rates(model,h;sources=links)(p),sum(exact);atol=1.e-11)
  end
end

@testset "An endpoint event has no later exposure" begin
  g,t = DiseaseGraph(:SIS), (0.,1.)
  hazard = LocalRate((q,pop,i,s,k)->error("unscored acquisition"); parameters=())
  pop = Population(DataFrame(id=[1]))
  rates = (acquire=RateFormula(:x)*hazard,recover=RateFormula(:y))
  p = (x=2.,y=3.)
  for (conditioning,time) in ((:fixed,1.),(:first_event,.7))
    h = History(g,[:I],t,[Event(1,1,:recover,time)])
    model = EpidemicModel(ILM,g,pop,h.initial,t,rates;conditioning=conditioning)
    @test isapprox(prepare_rates(model,h;backend=:table)(p),replay(model,h,p).epidemic;atol=1.e-12)
  end
end

@testset "Legacy conditioning skips periods before the first jump" begin
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:2))
  feature = LocalRate((p,pop,i,s,k) -> k == 3 ? Float64(i) : error("unscored period");
                      parameters=())
  rates = (acquire=RateFormula(:x)*feature,recover=.4)
  p = (x=.5,)
  m = EpidemicModel(ILM,g,pop,[:S,:S],(0.,1.),rates;
                    conditioning=:first_event,changes=[.25,.5])
  for date in (.5,.75)
    h = History(g,m.initial,m.window,[Event(1,2,:acquire,date),Event(2,1,:acquire,.9)])
    target = log(2/3) - (.5+.4)*(.9-date) + log(.5)
    @test replay(m,h,p).epidemic ≈ target
    @test replay(m,h,p;incremental=true).epidemic ≈ target
    @test prepare_rates(m,h;backend=:table)(p) ≈ target
  end
end

@testset "Prepared contact weights can be views of larger tables" begin
  g,pop = DiseaseGraph(SI), Population(DataFrame(id=1:3))
  h = History(g,[:I,:S,:S],(0.,1.),[Event(3,2,:infection,.5)])
  # This study uses three consecutive rows of a larger roster.
  spark = view([7.,.1,.2,.3,9.],2:4)
  contacts = fill(7.,5,5)
  W = view(contacts,2:4,2:4)
  W .= [0. 2. .5; 1. 0. 6.; 4. 3. 0.]
  risk = SourceRates(spark,RateFormula(:beta)*W)
  m = EpidemicModel(TNILM,g,pop,h.initial,h.window,(infection=risk,))
  p = (beta=.4,)
  links = [Transmission(EpisodeID(2,3),EpisodeID(1,0))]
  marginal = prepare_rates(m,h)
  joint = prepare_rates(m,h;sources=links)
  # The bystander has hazard 0.5 before the jump and 2.9 afterwards.
  @test marginal(p) ≈ -(1.5+2.9)/2
  @test joint(p) ≈ marginal(p)+log(.8)
  @test rate_gradient(marginal,p).gradient.beta ≈ -2.5
  @test rate_gradient(joint,p).gradient.beta ≈ -2.
  @test joint(p) ≈ sum(replay(m,h,p;sources=links))
end

@testset "Preparing one-pass pair rates from shared intervals" begin
  n = 40
  pop = Population(DataFrame(id=1:n))
  coefficient = LocalRate((p,pop,i,j,s,k) ->
    s[i] == :S && s[j] == :I ? p.scale*(i+j)/n : error("invalid endpoints");
    parameters=:scale,period=false)
  W = sparse([1,1,2,3],[2,3,3,4],[0.6,0.4,0.2,0.9],n,n)
  p = (contact=0.3,scale=0.25)
  for weight in (coefficient,W)
    risk = SourceRates(0.2,RateFormula(:contact)*weight)
    for conditioning in (:fixed,:first_event), start in (:S,:I)
      initial = [start;fill(:S,n-1)]
      m = ILM(pop,SIR(risk,0.5);initial,window=(0.,6.),conditioning)
      events = [Event(2,:S=>:I,1.),Event(3,:S=>:I,2.),Event(2,:I=>:R,3.),
                Event(4,:S=>:I,5.)]
      h = History(m,events)
      prepared = prepare_rates(m,h,p)
      table = prepare_rates(m,h,p;backend=:table)
      @test (:intervals in prepared.backends) == (conditioning === :fixed || start === :S)
      @test prepared.exposure ≈ table.exposure
      @test prepared(p) ≈ table(p) ≈ replay(m,h,p).epidemic
      if conditioning === :first_event && start === :S
        tied = History(m,[Event(2,:S=>:I,1.),Event(3,:S=>:I,1.)];ties=:course)
        @test :intervals ∉ prepare_rates(m,tied,p).backends
        @test prepare_rates(m,tied,p)(p) ≈ replay(m,tied,p).epidemic
      end
    end
    changing = ILM(pop,SI(risk);initial=fill(:S,n),window=(0.,6.),changes=[2.])
    h = History(changing,[Event(1,:S=>:I,1.),Event(2,:S=>:I,4.)])
    @test :intervals ∉ prepare_rates(changing,h,p).backends
    @test prepare_rates(changing,h,p)(p) ≈ replay(changing,h,p).epidemic
  end
end

@testset "Planning and preparation agree at the rate bounds" begin
  low, high = 2.0^-144, 2.0^144
  for value in (0.,low,high)
    @test Pathogen._auto_rate(value)
    @test Pathogen._basis_value(value) == value
  end
  for value in (prevfloat(low),nextfloat(high),big"1e-400")
    @test !Pathogen._auto_rate(value)
    @test_throws Pathogen._UnstableRates Pathogen._basis_value(value)
  end
  @test Pathogen._in_basis_range(Gamma(2.,1.))
  @test !Pathogen._in_basis_range(Gamma(2.,high))
  @test !Pathogen._in_basis_range(Gamma(2.,low))
end
