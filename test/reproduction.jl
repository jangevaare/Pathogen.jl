@testset "Renewal estimates use local incidence and total infectious pressure" begin
  series = [3,2]
  weights = [0.75,0.25]
  x = estimate_Rt(series,weights;imported=[1,0],prehistory=[2,4],window=2,prior=Gamma(2.,1.))
  @test x.left == [0.0] && x.right == [2.0]
  @test x.pressure == [7.5]
  @test x.local_cases == [5.] && x.imported == [1.]
  @test x.mle[1] ≈ 5/7.5
  @test x.Rt[1] ≈ 7/8.5
  @test x.sd[1] ≈ sqrt(7)/8.5
  @test x.lower[1] ≈ quantile(Gamma(7.,1/8.5),.025)
  @test x.upper[1] ≈ quantile(Gamma(7.,1/8.5),.975)
  @test estimate_Rt(series,weights;prehistory=[2,4]).pressure == [3.5,3.25]
  absent = estimate_Rt([0,0,0],[1.0])
  @test absent.status == [:incomplete,:prior_only,:prior_only]
  @test ismissing(absent.Rt[1]) && ismissing(absent.mle[2])
  @test absent.Rt[2] == 5
  @test estimate_Rt([0],[1.0];prehistory=[1]).mle == [0.]
  bad = estimate_Rt([2,1],[1.0];prehistory=[0],window=2)
  @test bad.status == [:incompatible]
  @test ismissing(first(bad.Rt))
  @test_throws ArgumentError estimate_Rt([-1],[1.])
  @test_throws ArgumentError estimate_Rt([typemax(Int),1],[1.])
  @test_throws ArgumentError estimate_Rt([1],[1.];edges=[-1e308,1e308])
  @test_throws ArgumentError estimate_Rt([1],[-.5,1.5])
  @test_throws ArgumentError estimate_Rt([1],[.1,.5])
  @test_throws ArgumentError estimate_Rt(series,weights;edges=[1.,2.,4.])
  @test_throws ArgumentError estimate_Rt(series,weights;level=1.)
  @test_throws ArgumentError estimate_Rt(series,weights;window=0)
  @test_throws ArgumentError estimate_Rt(series,weights;prior=Normal())
  @test_throws DimensionMismatch estimate_Rt(series,weights;imported=[1])
end

@testset "Renewal and realized offspring use different clocks" begin
  g = DiseaseGraph(:SIS)
  t, initial = (0.,4.), fill(:S,3)
  h = History(g,initial,t,[Event(1,1,:acquire,.5),Event(2,2,:acquire,1.),
                           Event(3,1,:recover,1.25),Event(4,1,:acquire,2.),
                           Event(5,2,:recover,2.4),Event(6,3,:acquire,3.)])
  a,b,c,d = EpisodeID(1,1),EpisodeID(2,2),EpisodeID(1,4),EpisodeID(3,6)
  links = [Transmission(a,nothing),Transmission(b,a),Transmission(c,b),Transmission(d,c)]
  counts = episode_incidence(h,0:4;sources=links)
  @test counts.local_cases == [1,1,1,0]
  @test counts.imported == [1,0,0,0]
  @test episode_incidence(h,0:4;external=:local).local_cases == [2,1,1,0]
  @test_throws ArgumentError episode_incidence(h,0:4)
  @test_throws ArgumentError episode_incidence(h,0:5;sources=links)
  @test_throws ArgumentError episode_incidence(h,0:5;sources=links,assume_complete=true)
  @test_throws ArgumentError estimate_Rt(h,-1:4,[1.];sources=links,assume_complete=true)
  @test_throws ArgumentError episode_incidence(h,0:4;sources=links[1:3])
  @test_throws ArgumentError episode_incidence(h,0:4;sources=[links;links[1]])
  @test_throws ArgumentError episode_incidence(h,0:4;sources=[links[1:3];Transmission(d,a)])

  exact = estimate_Rt(h,0:4,Exponential(1.);sources=links)
  # The second acquisition is local, halfway through the first
  # source's first time unit. The discrete lag-one model cannot use it.
  @test exact.pressure[1] ≈ 1-exp(-.5)
  @test exact.mle[1] ≈ inv(1-exp(-.5))
  @test exact.pressure[2] ≈ exp(-.5)-exp(-1.5)+1-exp(-1.)
  @test all(==(:ok),exact.status)
  @test estimate_Rt(h,0:4,[1.];sources=links,prehistory=[0]).status[1] === :incompatible
  @test estimate_Rt(h,1:4,[1.];sources=links).pressure == [2.,1.,1.]
  @test estimate_Rt(h,0:4,Uniform(.6,1.1);sources=links).status[1] === :incompatible
  @test estimate_Rt(h,0:4,Uniform(.5,1.1);sources=links).status[1] === :incompatible
  @test_throws ArgumentError estimate_Rt(h,0:4,Normal();sources=links)
  offspring = cohort_reproduction(h,links,0:4)
  @test offspring.episodes == [2,1,1,0]
  @test offspring.offspring == [2,1,0,0]
  @test offspring.realized_R[1:3] == [1.,1.,0.]
  @test ismissing(offspring.realized_R[4])
  @test offspring.active_at_cutoff == [0,1,1,0]
  @test cohort_reproduction(h,links,0:2;cutoff=2.5).offspring == [2,0]
  @test cohort_reproduction(h,links,0:2;cutoff=3.).offspring == [2,1]
  @test_throws ArgumentError cohort_reproduction(h,links,0:3;cutoff=2.)
  @test_throws ArgumentError cohort_reproduction(h,links,0:4;cutoff=5.,assume_complete=true)

  C = Pathogen._CohortCount
  row = Pathogen._cohort_row(0.,1.,2.,[C(1,0,0),C(0,0,0),C(1,2,0)],.025)
  @test row[7:10] == (2/3,1.,0.,2.)
  middle = Pathogen._cohort_row(0.,1.,2.,[C(1,i,0) for i in 0:3],.25)
  @test middle[8:10] == (1.5,1.,2.)

  pop = Population(DataFrame(id=1:3))
  rng = StableRNG(1484)
  rates = (acquire=SourceRates(0.1,ones(3,3)),recover=0.5)
  m = EpidemicModel(TNILM,g,pop,initial,t,rates)
  fit = MCMC(m)
  start!(rng,fit;history=h,sources=links)
  start!(rng,fit;history=History(g,initial,t),sources=Transmission[])
  result = estimate_Rt(fit,0:4,Exponential(1.);burnin=0)
  @test result.Rt ≈ (exact.Rt .+ 5.0) ./ 2
  @test result.sd[1]^2 ≈ (exact.sd[1]^2+25)/2+(5-exact.Rt[1])^2/4
  @test result.prior_only == ones(Int,4)
  for (q,prob) in ((result.lower[1],.025),(result.upper[1],.975))
    @test (cdf(Gamma(1.,5.),q)+cdf(Gamma(2.,1/(0.2+1-exp(-.5))),q))/2 ≈ prob
  end
  per = estimate_Rt(fit,0:4,Exponential(1.);burnin=0,by_draw=true)
  @test per.chain == [fill(1,4);fill(2,4)]
  @test all(iszero,per.sweep)
  aggregate = cohort_reproduction(fit,0:4;burnin=0)
  @test aggregate.nonempty == [.5,.5,.5,0.]
  @test aggregate.realized_R[1:3] == offspring.realized_R[1:3]
  @test length(cohort_reproduction(fit,0:4;burnin=0,by_draw=true).sweep) == 8
  @test estimate_Rt(fit,0:4,[1.];prehistory=[0],burnin=0).status[1] == :incompatible

  legacy = MCMC(EpidemicModel(TNILM,g,pop,initial,t,rates;conditioning=:legacy))
  start!(rng,legacy;history=h,sources=links)
  @test_throws ArgumentError estimate_Rt(legacy,0:4,Exponential();burnin=0)
  @test_throws ArgumentError cohort_reproduction(legacy,0:4;burnin=0)
  @test estimate_Rt(legacy,0:4,Exponential();burnin=0,assume_complete=true).Rt ≈ exact.Rt
  @test cohort_reproduction(legacy,0:4;burnin=0,assume_complete=true).offspring == offspring.offspring

  marginal = MCMC(EpidemicModel(ILM,g,pop,initial,t,rates))
  start!(rng,marginal;history=h)
  z = sample_sources(StableRNG(87),marginal,first(marginal.markov_chains).current)
  @test isequal(estimate_Rt(StableRNG(87),marginal,0:4,Exponential();burnin=0),
                estimate_Rt(h,0:4,Exponential();sources=z))
  @test isequal(cohort_reproduction(StableRNG(87),marginal,0:4;burnin=0),
                cohort_reproduction(h,z,0:4))

  unknown = MCMC(EpidemicModel(ILM,g,pop,initial,t,(acquire=0.1,recover=0.5)))
  start!(rng,unknown;history=h)
  @test_throws ArgumentError estimate_Rt(rng,unknown,0:4,[1.];burnin=0)
  @test estimate_Rt(unknown,0:4,[1.];burnin=0,external=:local).local_cases == [2,1,1,0]
end

@testset "Entry is not an observed time of acquisition" begin
  g = DiseaseGraph(:SIS)
  h = History(g,[:I,:S],(0.,2.),[Event(1,2,:acquire,1.0)])
  sources = [Transmission(EpisodeID(2,1),EpisodeID(1,0))]
  @test_throws ArgumentError estimate_Rt(h,0:2,Exponential(1.);sources=sources)
  known = estimate_Rt(h,0:2,Exponential(1.);sources=sources,prehistory=[-1.0])
  @test known.pressure[1] ≈ exp(-1)-exp(-2)
  @test known.local_cases == [1,0]
  @test cohort_reproduction(h,sources,0:2).offspring == [0,0]
end

@testset "Reproduction windows respect dates and numerical limits" begin
  g = DiseaseGraph(SI)
  a = History(g,fill(:S,3),(0.,.5),[Event(1,1,:infection,.1),Event(2,2,:infection,.2),
                                   Event(3,3,:infection,.29)])
  # The inferred calendar should match explicit decimal bins.
  for (lag,count) in enumerate([1.,1.,1.])
    w = [Float64(i==lag) for i in 1:3]
    r = estimate_Rt(a,.3:.1:.5,w;external=:local)
    @test r.pressure[1] == count
  end
  # A jump exactly on the left edge is excluded. The very next
  # representable time belongs to the bin, even on a shifted calendar.
  for start in (0.,1.e15)
    t = start+1
    h = History(g,[:S,:S],(start,start+3),
                [Event(1,1,:infection,t),Event(2,2,:infection,nextfloat(t))])
    r = estimate_Rt(h,[start+2,start+3],[1.];external=:local)
    @test r.pressure == [1.]
    @test r.status == [:ok]
  end
  for mass in (big"1e-400",-big"1e-400")
    @test_throws ArgumentError estimate_Rt([1],[mass,1];prehistory=[0,1])
  end
  offset = 1.7e9
  edges = [offset + j/10 for j in 0:10]
  grid = estimate_Rt(ones(Int,10),[1.];edges=edges,prehistory=[1])
  @test grid.left == edges[1:end-1] && grid.right == edges[2:end]
  @test grid.pressure == ones(10)
  edges[4] += 0.0001
  @test_throws ArgumentError estimate_Rt(ones(Int,10),[1.];edges=edges)
  h = History(g,[:I,:S],(0.,1001.),[Event(1,2,:infection,1000.)])
  z = [Transmission(EpisodeID(2,1),EpisodeID(1,0))]
  expired = estimate_Rt(h,[1.,2.,4.],Uniform(0.,1.);sources=z)
  @test expired.status == [:prior_only,:prior_only]
  tiny = estimate_Rt(h,[999.,1000.],Exponential(1.);sources=z,prehistory=[0.])
  @test tiny.status == [:underflow]
  @test ismissing(tiny.Rt[1])
  x = estimate_Rt([0],[1.];prehistory=[0],prior=Gamma(1.,1.e155))
  @test x.sd[1] ≈ 1.e155
  latent = DiseaseGraph(:SEIRS)
  h = History(latent,[:S],(0.,3.),[Event(1,1,:acquire,.6),Event(2,1,:progress,1.8)])
  @test episode_incidence(h,0:3;external=:local).local_cases == [1,0,0]
  for family in (ILM,TNILM)
    p = Population(DataFrame(id=1:3))
    m = EpidemicModel(family,g,p,fill(:S,3),(0.,3.),
                      (infection=SourceRates(1.,ones(3,3)),))
    sim = Simulation(m)
    @test_throws ArgumentError estimate_Rt(sim,0:3,Exponential())
    @test_throws ArgumentError cohort_reproduction(sim,0:3)
    simulate!(StableRNG(26),sim)
    events = episode_incidence(StableRNG(30),sim,0:3)
    if family === TNILM
      @test isequal(episode_incidence(sim,0:3),events)
    end
    rt = estimate_Rt(StableRNG(30),sim,0:3,Exponential())
    @test events.local_cases == rt.local_cases
    @test events.imported == rt.imported
    cohorts = cohort_reproduction(StableRNG(30),sim,0:3)
    @test sum(cohorts.offspring) == sum(events.local_cases)
  end
end

@testset "Match EpiEstim for introductions and local cases" begin
  # EpiEstim 2.2-5, non_parametric_si, si_distr=c(0,.6,.3,.1),
  # t_start=4:8, t_end=6:10, mean_prior=2, std_prior=1.
  local_cases = [0,18,25,22,21,15,12,9,7,5]
  imports = [10,1,2,0,1,0,0,0,0,0]
  result = estimate_Rt(local_cases,[.6,.3,.1];imported=imports,window=3,prior=Gamma(4.,.5))
  @test result.status[1:3] == fill(:incomplete,3)
  @test result.left[4:8] == 3:7 && result.right[4:8] == 6:10
  # Reported by the R package, rounded to ten places.
  expected = [0.8781869688 0.1115298566 0.6733009134 1.1098732566
              0.7938931298 0.1100931687 0.5929173618 1.0237493340
              0.7117437722 0.1125365715 0.5084801858 0.9486527378
              0.7239819005 0.1279831278 0.4952030840 0.9955209390
              0.7246376812 0.1449275362 0.4689472999 1.0350752926]
  for (j,field) in enumerate((:Rt,:sd,:lower,:upper))
    @test maximum(abs.(result[!,field][4:8] .- expected[:,j])) < 1.e-9
  end
end

@testset "Calendar zero and a very wide mixture" begin
  h = History(DiseaseGraph(SI),[:S],(-1.,1.),[Event(1,1,:infection,0.)])
  z = [Transmission(EpisodeID(1,1),nothing)]
  bins = [-1.,-0.,1.]
  @test episode_incidence(h,bins;external=:local).local_cases == [1,0]
  @test cohort_reproduction(h,z,bins).episodes == [1,0]
  @test estimate_Rt(h,bins,Exponential();sources=z).imported == [1,0]
  for (shape,scale) in ((1.,floatmax(Float64)),(4.,6.e307))
    r = estimate_Rt([0],[1.];prehistory=[0],prior=Gamma(shape,scale))
    @test r.status == [:prior_only]
    @test r.Rt[1] == shape*scale
    @test r.sd[1] ≈ sqrt(shape)*scale
  end
  # Half the posterior is effectively below the upper quantile. The
  # other half needs 95% of its mass, well within floating-point range.
  pair = [Gamma(1.,5.e307),Gamma(1.,1.)]
  @test Pathogen._rt_quantile(pair,0.975) ≈ -log(0.05)*5.e307
  @test isinf(Pathogen._rt_quantile(pair,0.99))
end

@testset "An interval endpoint between two groups of histories" begin
  # At the 25th percentile, the upper tail of the first component
  # balances three lower tails. Check the integer shapes with independent
  # Poisson tail sums. At shape 100,000 neither tail fits in a Float64.
  for (a,lower,upper) in ((1000,1.3836548153623996,1.388013072881565),
                          (100000,1.3862677861009581,1.3863117268861373))
    x,y = Gamma(a,1/a),Gamma(a,2/a)
    @test Pathogen._rt_quantile([x,y,y,y],0.25) ≈ lower
    @test Pathogen._rt_quantile([x,y,x,x],0.75) ≈ upper
    @test Pathogen._rt_quantile([x,x,y,y],0.25) ≈ quantile(x,0.5)
  end
  # Half the weight at each extreme puts the lower quartile at
  # the median of the smaller component. With a quarter of the weight
  # there instead, solve exp(-u) = 3*(1-exp(-u*1e-600)).
  x,y = Gamma(1.,1e-300), Gamma(1.,1e300)
  @test Pathogen._rt_quantile([x,y],0.25) ≈ log(2)*1e-300
  @test Pathogen._rt_quantile([x,y,y,y],0.25) ≈ 1.3732275244023901e-297
  # For small shape, solve 1-exp(-u) + (u*1e-600)^a / Gamma(a+1) = 0.5.
  @test Pathogen._rt_quantile([x,Gamma(0.002,1e300)],0.25) ≈ 0.5743009222184061e-300
end

@testset "Renewal pressure on short windows and in the tail" begin
  g = DiseaseGraph(SI)
  endtime = nextfloat(1.)
  h = History(g,[:I,:S],(0.,2.),[Event(1,2,:infection,endtime)])
  link = [Transmission(EpisodeID(2,1),EpisodeID(1,0))]
  bins = [1.,endtime]
  r = estimate_Rt(h,bins,Exponential();sources=link,prehistory=[-1.])
  @test r.status == [:ok]
  @test r.pressure[1] ≈ exp(-2)*eps(1.)
  @test_throws ArgumentError estimate_Rt(h,bins,Gamma(2.,1.);sources=link,prehistory=[-1.])
  lo = 2.0^-40
  edges = [nextfloat(lo,i) for i in 0:4]
  short = History(g,[:I,:S],(0.,1.),[Event(1,2,:infection,last(edges))])
  pressure = estimate_Rt(short,edges,Uniform(0.,1.);sources=link,prehistory=[0.])
  @test pressure.pressure ≈ fill(eps(lo),4)
  @test all(==(:ok),pressure.status)
  @test pressure.local_cases == [0,0,0,1]

  entry = History(g,[:I],(0.,800.))
  tail = estimate_Rt(entry,[744.6,744.6+log(2.),784.6],Exponential();
                     window=2,sources=Transmission[],prehistory=[0.])
  @test tail.status == [:ok]
  @test tail.pressure[1] == nextfloat(0.)
  # No recorded jump means a compact course supplies no calendar.
  legacy = History(Events{SI}([-Inf]))
  @test_throws ArgumentError estimate_Rt(legacy,0:1,Exponential();
      sources=Transmission[],prehistory=[0.])
  cases = estimate_Rt(legacy,0:1,Exponential();assume_complete=true,
                      sources=Transmission[],prehistory=[0.])
  @test cases.pressure[1] ≈ 1-exp(-1.)
  missinglag = estimate_Rt(legacy,5:6,[1.];assume_complete=true,sources=Transmission[])
  @test missinglag.status == [:incomplete]
end

@testset "Ordering simultaneous events does not extend follow-up" begin
  g = DiseaseGraph(SI)
  pop = Population(DataFrame(id=[1]))
  jumps = [Event(1,1,:infection,0.8)]
  ordered = History(g,[:S],(0.,2.),jumps;ties=:course)
  implicit = History(Events{SI}([0.8]))
  links = [Transmission(EpisodeID(1,1),nothing)]
  @test episode_incidence(ordered,0:2;sources=links).imported == [1,0]
  @test_throws ArgumentError episode_incidence(ordered,0:4;sources=links,assume_complete=true)
  @test_throws ArgumentError cohort_reproduction(copy(ordered),links,0:2;cutoff=4.,assume_complete=true)
  @test_throws ArgumentError estimate_Rt(retime(ordered,1,1.),-1:2,[1.];sources=links,assume_complete=true)
  tied = History(g,[:S,:S],(0.,2.),[Event(2,2,:infection,.8),jumps[1]];ties=:course)
  @test episode_incidence(tied,0:2;external=:local).local_cases == [2,0]
  @test_throws ArgumentError episode_incidence(tied,0:3;external=:local,assume_complete=true)
  for h in (implicit,copy(implicit),retime(implicit,1,.8))
    @test_throws ArgumentError episode_incidence(h,0:4;sources=links)
    @test episode_incidence(h,0:4;sources=links,assume_complete=true).imported == [1,0,0,0]
  end
  for h in (ordered,implicit)
    m = EpidemicModel(TNILM,g,pop,h.initial,h.window,(infection=SourceRates(.5,zeros(1,1)),))
    fit = MCMC(m)
    start!(StableRNG(92),fit;history=h,sources=links)
    @test_throws ArgumentError estimate_Rt(fit,0:4,Exponential();assume_complete=true,burnin=0)
    @test_throws ArgumentError cohort_reproduction(fit,h.window;cutoff=4.,assume_complete=true,burnin=0)
  end
end
