function share_density(d,z)
  value = (d.a-1)*log1p(-z)+(d.b-1)*log(z)
  for i in eachindex(d.u)
    value += log(d.u[i]*(1-z)+d.v[i]*z)
  end
  return value
end

@testset "Exact updates for Gamma rates" begin
  rng = StableRNG(152)
  graph = DiseaseGraph(:SIS)
  initial, window = [:I,:S,:S], (0.,4.)
  pop = Population(DataFrame(id=1:3))
  W = [0.0 2.0 1.0; 0.1 0.0 3.0; 0.6 0.5 0.0]
  rates = (acquire=SourceRates(RateFormula(:x),RateFormula(:y)*W),
           recover=RateFormula(:r))
  h = History(graph,initial,window,[Event(1,2,:acquire,1.),Event(2,3,:acquire,2.),
                                   Event(3,1,:recover,3.)])
  p = (x=0.2,y=0.5,r=0.4)
  priors = (x=Gamma(2.,1.),y=Gamma(1.5,0.5),r=Gamma(2.,0.25))
  m = EpidemicModel(ILM,graph,pop,initial,window,rates)
  plan = prepare_rates(m,h)
  d = Pathogen._pair_law(plan,p,priors,(:x,:y))
  # The two unassigned cases contribute (x+2y)(x+4y). At-risk time
  # is 2+1+0+1. Weighted exposure is 3+4+0+0.7.
  @test (d.a,d.b) == (2.,1.5)
  @test d.rx ≈ 5.
  @test d.ry ≈ 9.7
  weights = [2*3/d.rx^2,6*2*1.5/(d.rx*d.ry),8*1.5*2.5/d.ry^2]
  @test Pathogen._component_weights(d) ≈ weights ./ sum(weights)
  posterior(q) = sum(replay(m,h,q;priors=priors))
  function transformed(q)
    s = d.rx*q.x+d.ry*q.y
    return logpdf(Gamma(d.a+d.b+2,1.),s)+share_density(d,d.ry*q.y/s)-log(s)
  end
  for q in ((x=0.8,y=0.03,r=p.r),(x=0.3,y=1.9,r=p.r))
    @test transformed(q)-transformed(p) ≈ posterior(q)-posterior(p)
  end
  fullscale = Pathogen._scale_law(plan,p,priors,keys(priors))
  @test first(Pathogen.Distributions.params(fullscale)) == 2+1.5+2+3
  for c in (0.25,1.2,3.)
    q = (x=c*p.x,y=c*p.y,r=c*p.r)
    @test logpdf(fullscale,c)-logpdf(fullscale,1.) ≈ posterior(q)-posterior(p)+2log(c)
  end
  recovered = Pathogen._scale_law(plan,p,priors,(:r,))
  @test mean(recovered)*p.r ≈ (2+1)/(4+8)
  @test_throws ArgumentError Pathogen._scale_law(plan,p,priors,(:x,))
  @test_throws ArgumentError RateGibbs()
  @test_throws ArgumentError RateGibbs(:r,:r)
  @test_throws ArgumentError RateGibbs(:r,:x,:y)
  @test_throws ArgumentError RateScale(:x,:x)

  @testset "Envelope and fallback" begin
    for n in (1,32,95)
      pair = Pathogen._RatePair(2.1,3.1,2.0,3.0,rand(rng,n),rand(rng,n))
      env = Pathogen._share_envelope(pair)
      @test env !== nothing
      cut = env.left === env.right ? env.left.at : env.left.r
      @test all(range(0.001,stop=0.999,length=301)) do z
        t = z < env.left.r ? env.left : env.right
        upper = share_density(pair,cut)+t.height+t.slope*(z-t.peak)
        share_density(pair,z) <= upper + 1.e-11
      end
      @test all(>(0),Pathogen._draw_pair(rng,pair))
    end
    pair = Pathogen._RatePair(0.5,0.7,2.,3.,ones(35),ones(35))
    @test Pathogen._share_envelope(pair) === nothing
    @test all(>(0),Pathogen._draw_pair(rng,pair))
  end

  for family in (ILM,TNILM)
    model = EpidemicModel(family,graph,pop,initial,window,rates)
    fit = MCMC(model;parameters=p,priors=priors,fixed_paths=h)
    start!(rng,fit;history=h)
    current = fit.markov_chains[1].current
    fixed = RateGibbs(:x,:y;condition_on_network=true)
    work = LikelihoodWorkspace(model)
    if family === TNILM
      state = apply_move(rng,fixed,fit.problem,current,work)
      @test state.sources == current.sources
      @test state.score ≈ replay(fit,state)
    else
      @test_throws ArgumentError apply_move(rng,fixed,fit.problem,current,work)
    end
    iterate!(rng,fit,5;moves=(RateGibbs(:x,:y),RateGibbs(:r),RateScale(:x,:y,:r)))
    for draw in fit.markov_chains[1].draws
      @test draw.score ≈ replay(fit,draw)
    end
    @test all(s -> s.kind == :gibbs,values(fit.markov_chains[1].stats))
    @test fit.markov_chains[1].current.parameters != p
  end

  @testset "No silent omission of evidence or denominators" begin
    legacy = EpidemicModel(ILM,graph,pop,initial,window,rates;conditioning=:first_event)
    step = RateGibbs(:x,:y)
    pref = prepare_rates(legacy,h)
    @test_throws ArgumentError Pathogen._pair_law(pref,p,priors,step.block)
    @test first(Pathogen.Distributions.params(Pathogen._scale_law(pref,p,priors,keys(priors)))) ==
          2+1.5+2+3-1
    law = VisitSchedule([(1,2.)];sensitivity=(i,t,p)->1-exp(-p.x))
    fit = MCMC(m,law,[true];parameters=p,priors=priors,fixed_paths=h)
    start!(rng,fit;history=h)
    @test_throws ArgumentError apply_move(rng,step,fit.problem,fit.markov_chains[1].current,
                                          LikelihoodWorkspace(m))
    weighted = EpidemicModel(TNILM,graph,pop,initial,window,rates;
                             tnprior=TransmissionNetworkPrior(ones(3),fill(0.5,3,3)))
    links = sample_sources(rng,weighted,h,p)
    joint = prepare_rates(weighted,h;sources=links)
    @test_throws ArgumentError Pathogen._pair_law(joint,p,priors,step.block)
    scale = Pathogen._scale_law(joint,p,priors,keys(priors))
    @test first(Pathogen.Distributions.params(scale)) == 2+1.5+2+3
    # Conditioning on the parents introduces normalized weights.
    # Scaling all rates preserves the conditional source probabilities.
    c = 2.5
    q = (x=c*p.x,y=c*p.y,r=c*p.r)
    base = replay(weighted,h,p;priors=priors,sources=links)
    changed = replay(weighted,h,q;priors=priors,sources=links)
    @test changed.source ≈ base.source
    adjusted = merge(p,(x=1.0,))
    jointfit = replay(weighted,h,adjusted;sources=links)
    @test joint(adjusted) ≈ jointfit.epidemic + jointfit.source
    @test !isapprox(jointfit.source,base.source)
    @test logpdf(scale,c)-logpdf(scale,1.) ≈ sum(changed)-sum(base)+2log(c)
    tied = History(graph,initial,window,[Event(1,2,:acquire,1.),Event(2,3,:acquire,1.)];
                   ties=:course)
    @test_throws ArgumentError prepare_rates(weighted,tied;sources=links)
  end
end
@testset "Large competing counts use bounded rejection, including endpoint modes" begin
  rng = StableRNG(918)
  for (a,b,u,v) in ((1.,1.,1.,1.), (1.,1.,1.,.05), (1.,1.,.04,1.),
                    # The mode is at one. Bisection after a Newton
                    # step can round up to exactly one on this path.
                    (1.,2.,1.,1/1.0001),
                    (1.1,0.5,.93,.97), (0.6,0.15,.2,.4), (0.2,0.3,.6,.6))
    d = Pathogen._RatePair(a,b,1.,2.,fill(u,128),fill(v,128))
    mirror = Pathogen._RatePair(b,a,2.,1.,d.v,d.u)
    bounds = Pathogen._share_bounds(d)
    smooth = Pathogen._RatePair(max(a,1.),max(b,1.),1.,2.,d.u,d.v)
    env = Pathogen._share_envelope(smooth)
    ref = share_density(smooth,env.left === env.right ? env.left.at : env.left.r)
    @test length(bounds) < 50
    for right in (false,true)
      parts = sort([t for t in bounds if t.right == right]; by=t->t.l)
      @test first(parts).l == 0 && last(parts).r == 0.5
      @test all(j -> parts[j].r == parts[j+1].l,1:length(parts)-1)
      law = right ? mirror : d
      @test all(parts) do t
        all((0.001,0.15,0.5,0.85,0.999)) do fraction
          z = t.l+fraction*(t.r-t.l)
          # Reconstruct the proposal log density using the piece mass.
          upper = if t.power < 1
            t.mass-t.power*log(t.r)+log(t.power)+(t.power-1)*log(z)
          else
            t.mass-Pathogen._time_logscale(t.slope,t.r-t.l)+t.slope*(z-t.peak)
          end
          gap = Pathogen._share_logaccept(d,t,z)
          gap <= 0 && isapprox(upper+ref+gap,share_density(law,z);atol=1.e-10)
        end
      end
    end
    @test all(>(0),Pathogen._draw_pair(rng,d))
  end
end

@testset "Stable rejection probabilities near a tangent" begin
  # Subtracting separately rounded log densities can make the
  # acceptance probability exceed one in both settings.
  u = vcat(ones(5000),fill(0.02,5000))
  for d in (Pathogen._RatePair(2.,2.,1.,1.,u,reverse(u)),
            Pathogen._RatePair(1.e12,1.e12,1.,1.,ones(32),ones(32)))
    t = first(Pathogen._share_bounds(d))
    @test !t.right && t.l < t.at < t.r
    @test Pathogen._share_logaccept(d,t,t.at) == 0
    z = t.at + 1.e-5*(t.r-t.at)
    logprob = Pathogen._share_logaccept(d,t,z)
    @test -1.e-8 < logprob < 0
    # The local gap is quadratic to second order.
    curvature = last(Pathogen._share_slope(d,t.at))
    @test isapprox(logprob,-curvature*(z-t.at)^2/2;rtol=1.e-5)
  end
end

@testset "An inactive term cannot overflow a rate draw" begin
  x, z = RateFormula(:x), RateFormula(:z)
  pop = Population(DataFrame(id=[1]))
  g, window = DiseaseGraph(SI), (0.,1.)
  p, priors = (x=1., z=1.e40), (x=Gamma(2.,1.),)
  h = History(g,[:S],window)
  # z^8 by itself overflows, but the second term is identically zero.
  m = EpidemicModel(ILM,g,pop,h.initial,window,(infection=x + 0.0*x*z^8,))
  rates = prepare_rates(m,h)
  @test rates(p) == replay(m,h,p).epidemic == -1.
  @test rate_gradient(rates,p).gradient == (x=-1., z=0.)
  law = Pathogen._scale_law(rates,p,priors,(:x,))
  @test Pathogen.Distributions.params(law) == (2.,0.5)
  rng = StableRNG(38)
  fit = MCMC(m;parameters=p,priors=priors,fixed_paths=h)
  start!(rng,fit;history=h)
  plan = sampling_plan(fit,ParameterValue(:x))
  @test first(plan.moves) isa RateGibbs
  iterate!(rng,fit,1,plan)
  d = first(fit.markov_chains).current
  @test d.parameters.z == p.z
  @test d.score ≈ replay(fit,d)
end

@testset "Independent rate blocks can have very different scales" begin
  g,t = DiseaseGraph(:SIS), (0.,1.e8)
  pop = Population(DataFrame(id=1:2))
  rates = (acquire=1.e40*RateFormula(:x),recover=1.e40*RateFormula(:y))
  m = EpidemicModel(ILM,g,pop,[:S,:I],t,rates)
  p, prior = (x=1.,y=1.), Gamma(2.,1.)
  fit = MCMC(m;fixed_paths=History(m),parameters=p,priors=(x=prior,y=prior))
  rng = StableRNG(2841)
  start!(rng,fit;history=History(g,m.initial,t))
  plan = sampling_plan(fit)
  @test length(plan.moves) == 2 && all(m -> m isa RateGibbs,plan.moves)
  iterate!(rng,fit,2,plan)
  for draw in first(fit.markov_chains).draws[2:end]
    @test all(v -> 0.0 < v < 2.0^-144,values(draw.parameters))
    @test draw.score ≈ replay(fit,draw)
  end
  mixed = (acquire=RateFormula(:x)+RateFormula(:z),recover=RateFormula(:y))
  model = EpidemicModel(ILM,g,pop,m.initial,t,mixed)
  h = History(g,m.initial,t,[Event(1,1,:acquire,.5)])
  p = (x=.2,y=1.e-60,z=.6)
  law = Pathogen._pair_law(prepare_rates(model,h),p,(x=prior,z=prior),(:x,:z))
  @test law.rx == law.ry == 1.5
  @test law.u == law.v == [1.]
end

@testset "A fixed zero does not compete with an unknown rate" begin
  rng = StableRNG(1927)
  g, pop = DiseaseGraph(:SIS), Population(DataFrame(id=[1]))
  h = History(g,[:S],(0.,1.),[Event(1,1,:acquire,.5)])
  x,y,z = RateFormula(:x),RateFormula(:y),RateFormula(:z)
  m = EpidemicModel(ILM,g,pop,h.initial,h.window,(acquire=x+y+z,recover=0.))
  p = (x=.4,y=.6,z=0.)
  priors = (x=Gamma(2.,1.),y=Gamma(2.,1.))
  prepared = prepare_rates(m,h)
  # One event contributes (x+y) exp(-(x+y)/2). Each rate accounts
  # for half the probability after integrating over the rates.
  pair = Pathogen._pair_law(prepared,p,priors,(:x,:y))
  @test pair.a == pair.b == 2.0
  @test pair.rx == pair.ry == 1.5
  @test pair.u == pair.v == [1.]
  scale = Pathogen._scale_law(prepared,p,priors,(:x,:y))
  @test Pathogen.Distributions.params(scale) == (5.,2/3)
  for delta in (0.7,1.6)
    q = (x=delta*p.x,y=delta*p.y,z=0.)
    difference = sum(replay(m,h,q;priors=priors))-sum(replay(m,h,p;priors=priors))
    @test difference + log(delta) ≈ logpdf(scale,delta)-logpdf(scale,1.)
  end
  nonzero = (x=p.x,y=p.y,z=0.1)
  @test_throws ArgumentError Pathogen._pair_law(prepared,nonzero,priors,(:x,:y))
  @test_throws ArgumentError Pathogen._scale_law(prepared,nonzero,priors,(:x,:y))
  tiny = (x=p.x,y=p.y,z=big"1e-500")
  @test_throws DomainError Pathogen._pair_law(prepared,tiny,priors,(:x,:y))
  @test_throws DomainError Pathogen._scale_law(prepared,tiny,priors,(:x,:y))
  # Recovery is never evaluated on an empty susceptible path.
  dormant = EpidemicModel(ILM,g,pop,h.initial,h.window,(acquire=x,recover=z))
  fit = MCMC(dormant;fixed_paths=History(dormant),parameters=tiny,priors=(x=priors.x,))
  start!(rng,fit;history=History(g,h.initial,h.window))
  iterate!(rng,fit,2;moves=(UpdateParameters(),))
  @test all(d -> replay(fit,d) ≈ d.score, first(fit.markov_chains).draws)
  fixed = MCMC(m;fixed_paths=h,parameters=p,priors=priors)
  start!(rng,fixed;history=h)
  step = first(sampling_plan(fixed).moves)
  @test step isa RateGibbs && step.block == (:x,:y)
  iterate!(rng,fixed,2;moves=(step,RateScale(:x,:y)))
  for draw in fixed.markov_chains[1].draws
    @test draw.parameters.z == 0.0
    @test draw.score ≈ replay(fixed,draw)
  end
  single = EpidemicModel(ILM,g,pop,h.initial,h.window,(acquire=x+z,recover=0.))
  @test Pathogen.Distributions.params(Pathogen._scale_law(prepare_rates(single,h),(x=1.,z=0.),priors,(:x,))) == (3.,2/3)
end

@testset "Start an exact rate update at a supported boundary" begin
  rng = StableRNG(7703)
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=[1]))
  h = History(g,[:S],(0.,1.))
  x,y,z = RateFormula(:x),RateFormula(:y),RateFormula(:z)
  prior = Gamma(1.,1.)
  for (rate,p) in ((x,(x=1.,)),(x+y,(x=1.,y=1.)),(x+y+z,(x=1.,y=1.,z=1.)))
    m = EpidemicModel(ILM,g,pop,[:S],(0.,1.),(acquire=rate,recover=0.))
    priors = NamedTuple{keys(p)}(map(_ -> prior,values(p)))
    fit = MCMC(m;fixed_paths=h,parameters=p,priors=priors)
    initial = NamedTuple{keys(p)}(map(_ -> 0.,values(p)))
    start!(rng,fit;history=h,parameters=initial)
    plan = sampling_plan(fit)
    if length(p) == 3
      @test first(plan.moves) isa RateScale
      old = fit.markov_chains[1].current
      work = LikelihoodWorkspace(m)
      @test apply_move(rng,first(plan.moves),fit.problem,old,work) === old
      @test work.outcome === :infeasible
    else
      @test first(plan.moves) isa RateGibbs
    end
    iterate!(rng,fit,2,plan)
    state = fit.markov_chains[1].current
    if length(p) < 3
      @test all(>(0),values(state.parameters))
    end
    @test state.score ≈ replay(fit,state)
  end
  # A normalized direction is allowed to be smaller than either input.
  m = EpidemicModel(ILM,g,pop,[:S],(0.,1.),(acquire=x+y+z,recover=0.))
  p = (x=2.0^-144,y=2.0^144,z=1.)
  fit = MCMC(m;fixed_paths=h,parameters=p,priors=(x=prior,y=prior,z=prior))
  start!(rng,fit;history=h)
  move = first(sampling_plan(fit).moves)
  @test move isa RateScale
  old = fit.markov_chains[1].current
  draw = apply_move(rng,move,fit.problem,old,LikelihoodWorkspace(m))
  @test draw.parameters.y != p.y
  @test draw.parameters.x/draw.parameters.y ≈ p.x/p.y
  @test draw.score ≈ replay(fit,draw)
end

@testset "Conditional rates with a shared multiplier" begin
  # Each hazard has two terms in the full model. Holding z fixed
  # leaves one acquisition count for x and one recovery count for y.
  x, y, z = RateFormula(:x), RateFormula(:y), RateFormula(:z)
  rates = (acquire=x+x*z, recover=y+y*z)
  g, pop = DiseaseGraph(:SIS), Population(DataFrame(id=[1]))
  m = EpidemicModel(ILM,g,pop,[:S],(0.,4.),rates)
  h = History(g,m.initial,m.window,[Event(1,1,:acquire,1.),Event(2,1,:recover,3.)])
  p, priors = (x=0.1,y=0.3,z=2.), (x=Gamma(1.,0.5),y=Gamma(3.,1.))
  law = Pathogen._pair_law(prepare_rates(m,h,p),p,priors,(:x,:y))
  # Two days in each state, with 1 + z = 3.
  @test (law.a,law.b,law.rx,law.ry) == (2.,4.,8.,7.)
  @test isempty(law.u) && isempty(law.v)
  fit = MCMC(m; parameters=p,priors=priors,fixed_paths=h)
  rng = StableRNG(15)
  start!(rng,fit;history=h)
  iterate!(rng,fit,2;moves=(RateGibbs(:x,:y),))
  saved = first(fit.markov_chains).current
  @test saved.parameters.z == p.z
  @test replay(fit,saved) ≈ saved.score
end

@testset "Linearity depends on nonzero exposure and jump coefficients" begin
  g, pop = DiseaseGraph(:SIS), Population(DataFrame(id=[1]))
  x,y = RateFormula(:x),RateFormula(:y)
  p, priors = (x=.4,y=.6), (x=Gamma(2.,1.),y=Gamma(2.,1.))
  h = History(g,[:S],(0.,1.))
  rates = (acquire=x+y+0.0*x*y,recover=0.)
  m = EpidemicModel(ILM,g,pop,h.initial,h.window,rates)
  law = Pathogen._pair_law(prepare_rates(m,h),p,priors,(:x,:y))
  @test law.rx == law.ry == law.a == law.b == 2.
  @test isempty(law.u) && isempty(law.v)
  fit = MCMC(m;fixed_paths=h,parameters=p,priors=priors)
  step = first(sampling_plan(fit).moves)
  @test step isa RateGibbs && step.block == (:x,:y)

  # At the change, the jump rate is x+y+x*y. The susceptible time in
  # the second period is zero, but the nonlinear jump still matters.
  active = LocalRate((p,pop,i,s,k) -> k == 2 ? 1.0 : 0.0;parameters=())
  rates = (acquire=x+y+x*y*active,recover=0.)
  m = EpidemicModel(ILM,g,pop,h.initial,h.window,rates;changes=[.5])
  jump = History(g,h.initial,h.window,[Event(1,1,:acquire,.5)])
  plan = prepare_rates(m,jump)
  @test plan(p) ≈ log(p.x+p.y+p.x*p.y)-.5
  @test_throws ArgumentError Pathogen._pair_law(plan,p,priors,(:x,:y))
  @test_throws ArgumentError Pathogen._pair_law(prepare_rates(m,h),p,priors,(:x,:y))
end

@testset "A common prior weight cancels for each acquisition" begin
  g = DiseaseGraph(SI)
  h = History(g,[:I,:S,:S],(0.,1.),[Event(11,2,:infection,.5),Event(12,3,:infection,.75)])
  links = [Transmission(EpisodeID(2,11),EpisodeID(1,0)),
           Transmission(EpisodeID(3,12),EpisodeID(2,11))]
  p, priors = (x=.4,y=.6), (x=Gamma(2.,1.),y=Gamma(2.,1.))
  rates = (infection=SourceRates(RateFormula(:x),RateFormula(:y)*ones(3,3)),)
  pop = Population(DataFrame(id=1:3))
  function model(w)
    prior = TransmissionNetworkPrior([0.,2.,w],[0. 2. 3.;0. 0. 3.;0. 0. 0.])
    EpidemicModel(TNILM,g,pop,h.initial,h.window,rates;tnprior=prior)
  end
  m = model(3.)
  plan = prepare_rates(m,h;sources=links)
  @test isempty(plan.signs)
  @test plan(p) ≈ 2log(p.y) - 1.25*p.x - 1.5*p.y
  pair = Pathogen._pair_law(plan,p,priors,(:x,:y))
  @test (pair.a,pair.b,pair.rx,pair.ry) == (2.,4.,2.25,2.5)
  rng = StableRNG(414)
  fit = MCMC(m;parameters=p,priors=priors,fixed_paths=h)
  start!(rng,fit;history=h,sources=links)
  iterate!(rng,fit,2;moves=(RateGibbs(:x,:y;condition_on_network=true),))
  for d in first(fit.markov_chains).draws
    @test d.sources == links
    @test d.score ≈ replay(fit,d)
  end

  # An excluded external source or even a one-bit difference in its
  # prior weight prevents the same cancellation at the second jump.
  for w in (0.,prevfloat(3.),7.)
    m = model(w)
    conditional = prepare_rates(m,h;sources=links)
    @test !isempty(conditional.signs)
    for q in (p,(x=1.5,y=.3))
      score = replay(m,h,q;sources=links)
      @test conditional(q) ≈ score.epidemic + score.source
    end
    if w > 0
      @test_throws ArgumentError Pathogen._pair_law(conditional,p,priors,(:x,:y))
    end
  end
end
