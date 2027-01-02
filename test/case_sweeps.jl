@testset "Case date ratios agree with full replay" begin
  rng = MersenneTwister(290)
  pop = Population(DataFrame(id=1:4))
  # The same pair may stop contributing to one acquisition while
  # remaining feasible for another. Restrict the candidate set as well.
  pair = LocalRate((p,pop,i,j,s,k) -> (s[j] == :I && s[i] == :S) ? 0.05i + 0.1j : error())
  risk = SourceRates([0.2,0.4,0.3,0.1],pair;candidates=[[2,3],[1],[1,2],[3]])
  for (process,initial,conditioning,events) in (
      (SI(risk), [:I,:S,:S,:S], :fixed,
       [Event(2,:S=>:I,3.), Event(3,:S=>:I,4.)]),
      (SEI(risk,0.8), [:I,:S,:E,:S], :fixed,
       [Event(2,:S=>:E,3.), Event(2,:E=>:I,6.), Event(3,:E=>:I,4.)]),
      (SEIR(risk,0.8,0.5), [:I,:S,:E,:R], :fixed,
       [Event(1,:I=>:R,5.), Event(2,:S=>:E,3.), Event(2,:E=>:I,6.),
        Event(2,:I=>:R,7.), Event(3,:E=>:I,4.)]),
      (SEIR(risk,0.8,0.5), fill(:S,4), :first_event,
       [Event(1,:S=>:E,1.), Event(1,:E=>:I,2.), Event(1,:I=>:R,6.),
        Event(2,:S=>:E,1.5), Event(2,:E=>:I,3.), Event(2,:I=>:R,7.),
        Event(3,:S=>:E,4.), Event(3,:E=>:I,5.), Event(3,:I=>:R,9.),
        Event(4,:S=>:E,5.5), Event(4,:E=>:I,8.), Event(4,:I=>:R,10.)]))
    m = TNILM(pop,process;initial,window=(0.,12.),conditioning)
    h = History(m,events)
    roles = Pathogen._one_pass_edges(m.graph)
    # Each ordered pair contributes on a single interval, even when
    # either endpoint enters or leaves the observation window censored.
    setup = (;models=[m],roles)
    direct = Pathogen._allocation_statistics(setup,h,NamedTuple())
    table = Pathogen._prepare_statistics([m],h,NamedTuple(),:table)
    @test direct.backends == [:intervals]
    @test direct.exposure ≈ table.exposure
    @test direct.hazard ≈ table.hazard
    @test direct.first ≈ table.first
    d = Pathogen._case_dates(h,roles)
    rates = Pathogen._case_rates(m,NamedTuple(),d,roles)
    hazards = [isfinite(t) ? Pathogen._case_hazard(d,rates,i,t) : 0.
               for (i,t) in enumerate(d.acquired)]
    sources = [Transmission(EpisodeID(e.individual,e.id),nothing) for e in acquisitions(h)]
    current = replay(m,h;sources)
    for e in h, trial in 1:5
      i = e.individual
      acquire = e.transition === roles.acquisition.name
      onset = e.transition === roles.onset.name
      lo,hi = Pathogen._case_bounds(d,nothing,i,acquire,onset,0.,12.,(0.,Inf))
      t = lo + rand(rng)*(hi-lo)
      next = retime(h,e.id,t)
      score = replay(m,next;sources)
      survival = Pathogen._case_survival(d,rates,i,acquire,onset,e.time,t)
      jumps = Pathogen._case_jumps!(Tuple{Int,Float64,Float64}[],hazards,copy(hazards),
                                     d,rates,i,acquire,onset,e.time,t)
      # Holding the external assignments fixed cancels the changes to
      # the marginal jump hazards, leaving only the exposure difference.
      @test survival ≈ sum(score) - sum(current) atol=1e-12
      before = Pathogen._wide_case_exposure(m,h,(;))
      after = Pathogen._wide_case_exposure(m,next,(;))
      reference = Float64(before-after)
      wide = Pathogen._wide_case_survival(m,(;),d,rates,roles,i,acquire,onset,e.time,t)
      @test wide == reference
      @test survival ≈ reference atol=1e-12
      @test survival + jumps ≈ score.epidemic - current.epidemic atol=1e-12
    end
  end
end

@testset "Date windows screen only pairs with no possible overlap" begin
  pop = Population(DataFrame(id=1:4))
  pairs = LocalRate((p,pop,i,j,s,k) -> s[i] === :S && s[j] === :I ? i+0.1j : error())
  m = ILM(pop,SI(SourceRates(0.5,pairs)); initial=[:I,:S,:S,:S],window=(0.,4.))
  cases = CaseReports([nothing,1.,3.,nothing];delay=(0.,0.5))
  problem = InferenceProblem(m;constraints=cases)
  setup = Pathogen._case_setup(problem)
  h = History(m,[Event(2,:S=>:I,0.8),Event(3,:S=>:I,2.8)])
  dates = Pathogen._case_dates(h,setup.roles)
  work = Pathogen.LikelihoodWorkspace(m)
  @test work.date_pairs === nothing
  pair = Pathogen._date_pairs!(work,4)
  fill!(pair,NaN)
  table = Pathogen._case_rates(m,(;),dates,setup.roles,pair;bounds=setup.bounds)
  @test Pathogen._date_pairs!(work,4) === table.pair
  @test all(isfinite,table.pair)
  @test all(iszero,table.pair[4,:])
  @test table.pair[3,2] == 0
  @test table.pair[2,3] == 3.2
  @test table.pair[1,2] == 2.1
  @test table.pair[3,4] == 4.3
  fixed = Pathogen._case_model(m,setup.roles,table)
  @test Pathogen._case_score(problem,fixed,h,(;),setup.roles,dates) ≈ replay(m,h)
  tied = History(m,[Event(2,:S=>:I,1.),Event(3,:S=>:I,1.)];ties=:course)
  @test Pathogen._case_intervals(tied,setup.roles) === nothing
end

@testset "Case statistics keep factorized sources pooled" begin
  pop = Population(DataFrame(id=1:4))
  risk = SourceRates(0.2,FactorizedRates(1.,[0.1,0.3,0.2,0.1]))
  m = ILM(pop,SI(risk);initial=[:I,:S,:S,:S],window=(0.,6.))
  h = History(m,[Event(2,:S=>:I,2.),Event(3,:S=>:I,5.)])
  setup = (;models=[m],roles=Pathogen._one_pass_edges(m.graph),fixed=[false])
  d = Pathogen._allocation_statistics(setup,h,(;))
  @test d.backends == [:table]
  @test sum(log,d.hazard)-only(d.exposure) ≈ replay(m,h).epidemic
end

@testset "Date updates keep small rates beside dominant sources" begin
  d = Pathogen._CaseDates([1.,4.],[3.,5.],[7.,8.])
  rates = (outside=[1.e20,1.],progression=[2.,2.],recovery=ones(2),
           pair=zeros(2,2),first_event=true)
  @test Pathogen._case_survival(d,rates,1,true,false,1.,2.) == 3.
  weights = [1. / 25.0^j for j in 0:11]
  n = length(weights)+1
  pair = zeros(n,n)
  pair[1:end-1,end] = weights
  d = Pathogen._CaseDates([fill(-Inf,n-1);3.],[fill(-Inf,n-1);3.],fill(5.,n))
  rates = (;pair,outside=zeros(n))
  hazards = zeros(n)
  hazards[n] = Pathogen._case_hazard(d,rates,n,3.)
  peaks = copy(hazards)
  pending = Tuple{Int,Float64,Float64}[]
  for j in eachindex(weights)
    jump = Pathogen._case_jumps!(pending,hazards,peaks,d,rates,j,false,false,5.,1.)
    if j < length(weights)
      @test isfinite(jump)
      i,hazards[n],peaks[n] = only(pending)
      @test i == n && hazards[n] ≈ sum(weights[j+1:end])
      d.removed[j] = 1.
    else
      @test jump == -Inf
    end
  end
end

@testset "Both date passes recover order, infectious status and sources" begin
  # With two susceptibles the total outside rate is 1. After the first
  # jump the remaining case has rates 1/2 from outside and 1/2 from the
  # first case. Thus the second time T is Erlang(2,1) truncated at 2.
  # The earlier time given T is uniform on (0,T), with either order equally
  # likely. Each case has probability 1/4 of infecting the other.
  pop = Population(DataFrame(id=1:2))
  rates = SourceRates(0.5,[0. 0.5; 0.5 0.])
  reports = CaseReports([2.,2.];delay=(0.,2.))
  # For T > 1 a named case is infectious at day 1 with probability
  # 1/(2T). For T <= 1 both are already infectious.
  mass = 1 - 3exp(-2.)
  average = 0.75 * (2 - 10exp(-2.)) / mass
  infectious = (1 - 2exp(-1.) + (exp(-1.) - exp(-2.))/2) / mass
  for family in (ILM,TNILM), strategy in (:case_pass,:case_sources)
    model = family(pop,SI(rates);initial=[:S,:S],window=(0.,2.))
    p = InferenceProblem(model;constraints=reports)
    method = family === TNILM ? :draw : :conditional
    qs = (InfectionDate(1),InfectionDate(2),InfectiousAt(1,1.),InfectedBy(2,1;estimator=method))
    plan = sampling_plan(p,qs...;strategy)
    fit = infer(MersenneTwister(6152),p,plan;chains=1,warmup=200,sweeps=6000)
    x,y,state,link = posterior(fit,qs)
    @test mean(x.draws.value .< y.draws.value) ≈ 0.5 atol=.04
    @test summary(x).estimate ≈ average atol=.04
    @test summary(state).estimate ≈ infectious atol=.04
    @test summary(link).estimate ≈ 0.25 atol=.04
  end
end

@testset "The bounded rate update covers both truncation regimes" begin
  rng = MersenneTwister(3118)
  prior = Uniform(0.,2.)
  for (a,z) in ((1,0.),(7,0.2),(5,4.99),(5,5.),(4,60.),(125,20.))
    # Independent midpoint integration on the unit interval.
    y = ((1:100000) .- 0.5) ./ 100000
    weight = @. y^(a-1) * exp(-z*y)
    @test Pathogen._log_bounded_integral(Float64(a),z) ≈ log(mean(weight)) atol=1.e-7
    x = [Pathogen._allocation_draw(rng,prior,a-1,z/2) for i in 1:4000]
    @test all(v -> 0. < v < 2.,x)
    @test mean(x) ≈ 2dot(weight,y)/sum(weight) atol=6std(x)/sqrt(length(x))
  end
  @test_throws ArgumentError RateAllocation(;passes=0)
end

@testset "Allocation reuses only coefficients independent of the proposal" begin
  calls = zeros(Int,3)
  function feature(k,f,inputs)
    LocalRate((p,pop,i,j,s,t) -> begin
      calls[k] += 1
      f(p)
    end;parameters=inputs,states=false,period=false)
  end
  a = RateFormula(:a)*feature(1,p -> p.x,:x)
  b = RateFormula(:b)*feature(2,p -> p.x+p.y,(:x,:y))
  c = RateFormula(:c)*feature(3,p -> 0.2,())
  pop = Population(DataFrame(id=1:2))
  graph = DiseaseGraph([:S,:I],[Transition(:acquire,:S,:I;acquisition=true)];infectious=[:I])
  m = EpidemicModel(ILM,graph,pop,[:I,:S],(0.,2.),(acquire=SourceRates(0.,a+b+c),))
  p = (a=.1,b=.2,c=.3,x=.4,y=.5)
  linear = Gamma(1.,1.)
  study = InferenceProblem(m;constraints=CaseReports([nothing,1.]),parameters=p,
    priors=(a=linear,b=linear,c=linear,x=Uniform(),y=Uniform()))
  h = History(m,[Event(2,:S=>:I,1.)])
  setup = Pathogen._allocation_setup(study)
  path = Pathogen._case_intervals(h,setup.roles)
  scratch = Pathogen._allocation_scratch(setup,length(h))
  current = Pathogen._allocation_statistics(setup,h,p,path,nothing,scratch)
  for (k,expected) in ((:y,[0,1,0]),(:x,[1,1,0]))
    q = merge(p,NamedTuple{(k,)}((.8,)))
    fill!(calls,0)
    trial = Pathogen._allocation_statistics(setup,h,q,path,current,scratch,k)
    @test calls == expected
    independent = Pathogen._prepare_statistics(setup.models,h,q,:table)
    @test trial.hazard == independent.hazard
    @test trial.exposure == independent.exposure
    @test trial.first == independent.first
  end
end

@testset "Competing rates and a feature reproduce an integrated posterior" begin
  # Initial case 1 and an external source compete for case 2. Integrate
  # out two unit exponential priors at each possible feature value.
  pop = Population(DataFrame(id=1:2))
  feature = LocalRate((p,pop,i,j,s,k) -> exp(-p.z);parameters=:z,states=false,period=false)
  rate = SourceRates(RateFormula(:a),RateFormula(:b)*feature)
  m = TNILM(pop,SI(rate);initial=[:I,:S],window=(0.,2.))
  cases = CaseReports([nothing,1.])
  p = InferenceProblem(m;constraints=cases,parameters=(a=1.,b=1.,z=0.5),
    priors=(a=Gamma(1.,1.),b=Gamma(1.,1.),z=Uniform()))
  rng = MersenneTwister(681)
  fit = start!(rng,MCMC(p))
  setup = Pathogen._allocation_setup(p)
  h = only(fit.markov_chains).current.history
  path = Pathogen._case_intervals(h,setup.roles)
  old = Pathogen._allocation_statistics(setup,h,p.parameters,path)
  q = merge(p.parameters,(z=0.75,))
  next = Pathogen._allocation_statistics(setup,h,q,path,old)
  table = Pathogen._prepare_statistics(setup.models,h,q,:table)
  @test old.exposure != next.exposure
  @test next.exposure ≈ table.exposure
  @test next.hazard ≈ table.hazard
  @test old.hazard ≈ Pathogen._prepare_statistics(setup.models,h,p.parameters,:table).hazard
  # A rejected proposal can be overwritten without erasing the baseline.
  buffers = Pathogen._allocation_scratch(setup,length(h))
  current = Pathogen._allocation_statistics(setup,h,p.parameters,path,nothing,buffers)
  proposal = Pathogen._allocation_statistics(setup,h,q,path,current,buffers)
  @test proposal.hazard == next.hazard
  retry = Pathogen._allocation_statistics(setup,h,q,path,current,buffers)
  @test retry.hazard == next.hazard
  @test current.hazard == old.hazard
  # Accepting changes which buffer can be reused on the next pass.
  returned = Pathogen._allocation_statistics(setup,h,p.parameters,path,retry,buffers)
  @test returned.exposure == old.exposure
  @test retry.exposure == next.exposure
  iterate!(fit,5000,Schedule(RateAllocation()))
  draws = only(fit.markov_chains).draws[201:end]
  z = 0.0005:0.001:0.9995
  f = exp.(-z)
  outside = @. 0.25 / (1+f)
  local_source = @. 0.5f / (1+f)^2
  total = sum(outside + local_source)
  # Conditional means of (a,b) for the outside and local allocations
  # are (1,1/(1+f)) and (1/2,2/(1+f)), respectively.
  @test mean(d -> d.parameters.a,draws) ≈ sum(outside + local_source/2)/total atol=.04
  @test mean(d -> d.parameters.b,draws) ≈ sum((outside + 2local_source)./(1 .+ f))/total atol=.04
  @test mean(d -> d.parameters.z,draws) ≈ dot(z,outside+local_source)/total atol=.04
  @test mean(d -> only(d.sources).source !== nothing,draws) ≈ sum(local_source)/total atol=.04
  @test all(d -> logtarget(p,d.state) ≈ sum(d.components), draws[1:100:end])
end

@testset "The first jump cancels one outside factor" begin
  rng = MersenneTwister(98)
  pop = Population(DataFrame(id=[1]))
  outside = RateFormula(:outside)
  model(a) = ILM(pop,SEIR(SourceRates(a,zeros(1,1)),0.5,0.8);
                 initial=[:S],window=(0.,8.),conditioning=:first_event)
  cases = CaseReports([3.];latency=(1.,2.),removals=[6.])
  p = InferenceProblem(model(outside);constraints=cases,parameters=(outside=0.1,),
    priors=(outside=Uniform(0.,0.3),))
  plan = sampling_plan(p,ParameterValue(:outside))
  @test plan.strategy == :case_pass
  @test last(plan.moves) isa RateAllocation
  fit = infer(rng,p,plan;chains=1,sweeps=1000,warmup=10)
  draws = only(fit.markov_chains).draws
  @test mean(d -> d.parameters.outside,draws) ≈ .15 atol=.012
  @test all(d -> logtarget(p,d.state) ≈ sum(d.components),draws)
  mixed = InferenceProblem(model(outside+0.1);constraints=cases,parameters=p.parameters,priors=p.priors)
  @test !model_capabilities(mixed).rate_allocation
  @test_throws ArgumentError Pathogen._allocation_setup(mixed)
end

@testset "Complete reports select full date traversals and preserve continuation" begin
  rng = MersenneTwister(563)
  pop = Population(DataFrame(id=1:4))
  risk = SourceRates(RateFormula(:outside),RateFormula(:beta)*[0. 1. 1. 1.; 0. 0. 1. 1.;
                                                              0. 0. 0. 1.; 0. 0. 0. 0.])
  records = CaseReports([nothing,3.,4.,nothing];delay=(0.,2.))
  for family in (ILM,TNILM)
    m = family(pop,SI(risk);initial=[:I,:S,:S,:S],window=(0.,6.))
    p = InferenceProblem(m;constraints=records,parameters=(outside=.1,beta=.2),
                         priors=(outside=Gamma(1.,.5),beta=Gamma(1.,.5)))
    qs = (InfectionDate(2),InfectiousAt(3,3.),InfectedBy(2,1),ParameterValue(:beta))
    plan = recommend(rng,p,qs...;chains=2,pilot=(refine=1,warmup=2,sweeps=8,batches=2))
    timing = plan.assessment.sampler.timing
    @test timing.strategy == [:case_pass,:case_sources]
    @test all(==(2),timing.dates_per_sweep)
    @test all(==(32),timing.date_attempts)
    @test all(iszero,timing.untouched_dates)
    @test all(iszero,timing.expected_untouched_dates)
    @test all(m -> !(m isa RateAllocation),sampling_plan(p;risk_update=identity).moves)
    for strategy in (:case_pass,:case_sources)
      s = sampling_plan(p,qs...;strategy)
      @test first(s.moves).condition_on_network == (strategy === :case_sources)
      fit = infer(MersenneTwister(88),p,s;chains=1,warmup=3,sweeps=8)
      # A paired schedule can share its exposure table. Applying the two
      # moves independently must consume the same random numbers, including
      # the intermediate draw of links in a joint chain.
      pair = deepcopy(fit)
      separate = only(pair.markov_chains).current
      direct = MersenneTwister(225)
      stream = copy(direct)
      work = Pathogen.LikelihoodWorkspace(m)
      for move in s.moves
        separate = Pathogen.apply_move(direct,move,p,separate,work)
      end
      iterate!(stream,pair,1,s)
      together = only(pair.markov_chains).current
      @test separate.history.events == together.history.events
      @test separate.parameters == together.parameters
      @test separate.sources == together.sources
      @test separate.components == together.components
      @test rand(direct) == rand(stream)
      @test move_diagnostics(pair).attempts == [2*(3+9),3+9]

      retained = only(fit.markov_chains).draws
      events = [copy(d.state.history.events) for d in retained]
      iterate!(fit,7,s)
      @test all(k -> retained[k].state.history.events == events[k],eachindex(events))
      whole = infer(MersenneTwister(88),p,s;chains=1,warmup=3,sweeps=15)
      @test question_draws(fit).value == question_draws(whole).value
      @test all(d -> logtarget(p,d.state) ≈ sum(d.components),only(fit.markov_chains).draws)
      @test first(move_diagnostics(fit).attempts) == 2*(3+15)
    end
    partial = InferenceProblem(m;constraints=CaseReports([nothing,3.,missing,nothing]),
                               parameters=p.parameters,priors=p.priors)
    @test !model_capabilities(partial).case_sweep
    @test_throws ArgumentError sampling_plan(partial;strategy=:case_pass)
  end
end

@testset "Small coefficients and very long exposures retain their rates" begin
  rng = MersenneTwister(165)
  pop = Population(DataFrame(id=1:2))
  for weight in (1.e-55,1.e55)
    m = ILM(pop,SI(SourceRates(0.,RateFormula(:beta)*[0. weight; 0. 0.]));
            initial=[:I,:S],window=(0.,2.))
    p = InferenceProblem(m;constraints=CaseReports([nothing,1.];delay=(0.,.5)),
                         parameters=(beta=inv(weight),),priors=(beta=Gamma(1.,1.),))
    f = start!(rng,MCMC(p))
    @test model_capabilities(p).rate_allocation
    iterate!(f,5,sampling_plan(p))
    @test all(d -> logtarget(p,d.state) ≈ sum(d.components),only(f.markov_chains).draws)
  end
end

@testset "A pilot adjusts only the scalar Gaussian walk in a rate allocation" begin
  for invalid in (0.,-1.,Inf,NaN,true)
    @test_throws ArgumentError RateAllocation(;walk_scale=invalid)
  end
  @test RateAllocation(;walk_scale=2).walk_scale === 2.0
  move = RateAllocation(;passes=3)
  label = "2 " * Pathogen._move_name(move)
  function pilot(n,k)
    stats = Pathogen._MoveStats(:sweep)
    stats.walk_attempts = n
    stats.walk_accepted = k
    # Conditional draws of the other rates moved the block every time.
    stats.changed = stats.attempts = n + 3
    (;stats=Dict(label => stats))
  end
  freeze(n,k) = Pathogen._freeze_allocation(move,2,[pilot(n,k)])
  @test freeze(10,10) === move
  @test freeze(100,45) === move
  @test freeze(100,0).walk_scale == 0.5
  @test freeze(100,100).walk_scale == 2.0
  @test freeze(100,60).walk_scale ≈ 1.19 * tanpi(0.30)
  @test freeze(100,60).passes == 3
  @test Pathogen._freeze_allocation(move,2,[pilot(90,35),pilot(10,10)]) === move
  fixed = RateAllocation(;walk_scale=1.1)
  @test Pathogen._freeze_allocation(fixed,2,[pilot(100,100)]) === fixed

  # Many known acquisitions but very little information about z.
  # An initial width proportional to 1/sqrt(n) accepts almost every step.
  n = 49
  pop = Population(DataFrame(id=1:n))
  feature = LocalRate((p,pop,i,j,s,k) -> 1 + 1e-5*p.z;
                      parameters=:z,states=false,period=false)
  m = ILM(pop,SI(SourceRates(0.,RateFormula(:b)*feature));
          initial=[:I;fill(:S,n-1)],window=(0.,3.))
  cases = CaseReports([nothing;fill(2.,n-1)];delay=(0.,1.))
  p = InferenceProblem(m;constraints=cases,parameters=(b=.05,z=.5),
                       priors=(b=Gamma(2.,0.05),z=Uniform()))
  base = sampling_plan(p,ParameterValue(:z))
  @test isnothing(last(base.moves).walk_scale)
  plan = recommend(MersenneTwister(112),p,ParameterValue(:z);chains=2,
                   pilot=(refine=1,warmup=48,sweeps=128,batches=8))
  @test plan.frozen
  @test last(plan.moves).walk_scale == 2.0
  @test isnothing(last(base.moves).walk_scale)
  # A monitored coefficient can benefit from more rate proposals
  # while the dates are fixed. IDs refer to the original stream even
  # when multiple bundles of estimators share one schedule.
  report = plan.assessment.sampler
  @test last(base.moves).passes == 2
  @test report.rate_passes == [2,2,6,6]
  @test report.strategies == [:case_pass,:case_sources,:case_pass,:case_sources]
  @test length(report.seeds) == length(report.strategies)
  for rows in (report.timing,report.effort,report.traces,report.moves,report.comparisons)
    @test sort(unique(rows.schedule_id)) == collect(1:4)
    @test rows.rate_passes == report.rate_passes[rows.schedule_id]
    @test rows.strategy == report.strategies[rows.schedule_id]
  end
  chosen = only(unique(row.rate_passes for row in eachrow(report.comparisons)
                       if row.candidate == report.selected))
  @test last(plan.moves).passes == chosen
  @test any(s -> occursin("in $chosen passes.",s),plan.notes)
  @test occursin("6 rate passes",sprint(show,plan))
  previous = Base.structdiff(report, NamedTuple{(:rate_passes,)})
  skipped = DataFrame(strategy=[:sir],path_attempts=[0],reason=["test omission"])
  previous = merge(previous,(;skipped))
  assessment = merge(plan.assessment,(sampler=previous,))
  saved = SamplingPlan(p,plan.strategy,plan.schedule,plan.questions,plan.estimators,
                       plan.notes,assessment)
  @test occursin("Excluded sir",sprint(show,saved))
  explicit,_ = Pathogen._sampler_candidates(MCMC(p),(ParameterValue(:z),);
                                             strategies=[:case_sources])
  @test last(only(explicit).moves).passes == 2
  for q in (ParameterValue(:b),InfectionDate(2))
    basic,_ = Pathogen._sampler_candidates(MCMC(p),(q,))
    @test length(basic) == 2
    @test all(s -> last(s.moves).passes == 2,basic)
  end
  # A budget that runs out on the first proposal cannot select the
  # extra rate work. Plans remain usable with the original defaults.
  elapsed = Ref(0.)
  stop = recommend(MersenneTwister(112),p,ParameterValue(:z);starts=plan.starts,
                   pilot=(seconds=1.,warmup=0,sweeps=8,batches=2),
                   _clock=() -> elapsed[],_cost=(args...) -> (elapsed[] += 2.))
  @test stop.assessment.status == :inconclusive
  @test stop.assessment.rounds == 0
  @test stop.strategy == base.strategy
  @test last(stop.moves).passes == 2
  @test isnothing(last(stop.moves).walk_scale)
  limited = recommend(MersenneTwister(112),p,ParameterValue(:z);starts=plan.starts,
                      pilot=(warmup=1,sweeps=8,batches=2,
                             sampler=(strategies=(:case_pass,:case_sources),)))
  @test limited.assessment.sampler.rate_passes == [2,2]
  fit = infer(MersenneTwister(113),p,plan;warmup=5,sweeps=100)
  @test last(fit.plan.moves) === last(plan.moves)
  rows = move_diagnostics(fit; include_walks=true)
  @test !hasproperty(move_diagnostics(fit), :walk_attempts)
  @test names(rows)[end-1:end] == ["walk_attempts", "walk_accepted"]
  for (i,chain) in enumerate(fit.markov_chains)
    date, block = eachrow(filter(r -> r.chain == i, rows))
    @test date.walk_attempts == date.walk_accepted == 0
    @test block.attempts == block.changed == 105
    @test ismissing(block.accepted)
    @test 0 < block.walk_accepted <= block.walk_attempts
    # Every pass can propose a coefficient. Independent prior proposals
    # are omitted from the Gaussian walk totals.
    @test block.attempts < block.walk_attempts < chosen * block.attempts
    @test all(d -> logtarget(p,d.state) ≈ sum(d.components), chain.draws)
  end
end

@testset "A date pass rejects a potential pair with an overflowing rate" begin
  # A later case could transmit to an earlier one if their order changes.
  # This product is never used when replaying their present order.
  pair = FactorizedRates([1.e200,0.],[0.,1.e200])
  m = ILM(Population(DataFrame(id=1:2)),SIR(SourceRates(0.1,pair),0.2);
          initial=[:S,:S],window=(0.,7.))
  h = History(m,[Event(1,:S=>:I,1.),Event(2,:S=>:I,2.)])
  @test isfinite(sum(replay(m,h)))
  reports = CaseReports([2.,3.];delay=(0.,2.),removals=[nothing,nothing])
  p = InferenceProblem(m;constraints=reports)
  setup = Pathogen._case_setup(p)
  dates = Pathogen._case_dates(h,setup.roles)
  @test_throws ArgumentError Pathogen._case_rates(m,p.parameters,dates,setup.roles;bounds=setup.bounds)
  acquire,remove = Pathogen._sir_edges(m.graph)
  sir,limits = Pathogen._sir_dates(p,h,acquire)
  @test_throws ArgumentError Pathogen._sir_rates(m,sir,p.parameters,acquire,remove)
end

@testset "The unscaled exposure must be representable for allocation" begin
  weights = [0. 1.e308;0. 0.]
  rates = SourceRates(0.,RateFormula(:b)*weights)
  m = ILM(Population(DataFrame(id=1:2)),SIR(rates,.3);initial=[:I,:S],window=(0.,4.))
  h = History(m,[Event(2,:S=>:I,2.),Event(1,:I=>:R,3.)])
  reports = CaseReports([nothing,2.];delay=(0.,.1),removals=[3.,nothing])
  p = InferenceProblem(m;constraints=reports,parameters=(b=.001,),priors=(b=Gamma(1.,.001),))
  @test isfinite(sum(replay(m,h,p.parameters)))
  setup = Pathogen._allocation_setup(p)
  @test_throws Pathogen._UnstableRates Pathogen._allocation_statistics(setup,h,p.parameters)
end

@testset "Repeated pair exposures follow the dates through a rate move" begin
  n = 64
  pop = Population(DataFrame(id=1:n))
  grid = [i == j ? Inf : Float64(mod(i+2j,5)) for j in 1:n, i in 1:n]
  kernel(p,x) = isfinite(x) ? exp(-16*p.z*x) : error("Diagonal reached")
  weights = LocalRate(kernel,grid;parameters=:z)
  # Candidate order and support need not be the same for all recipients.
  candidates = [isodd(i) ? [5,1,2,3] : [3,2,4] for i in 1:n]
  rates = SourceRates(0.1,RateFormula(:a)*weights;candidates)
  initial = fill(:S,n)
  initial[1] = :I
  model = ILM(pop,SIR(rates,0.5);initial,window=(0.,6.))
  dates = [i in 2:5 ? Float64(i) : nothing for i in 1:n]
  exits = [i == 1 ? 3.5 : nothing for i in 1:n]
  reports = CaseReports(dates;delay=(0.,1.),removals=exits)
  p = (a=0.1,z=0.2)
  study = InferenceProblem(model;constraints=reports,parameters=p,
                           priors=(a=Gamma(2.,0.1),z=Uniform()))
  h = History(model,[Event(1,:I=>:R,3.5); [Event(i,:S=>:I,i-0.25) for i in 2:5]])
  setup = Pathogen._allocation_setup(Pathogen._with_rate_cache(study))
  scratch = Pathogen._allocation_scratch(setup,length(h))
  @test count(!isnothing,scratch.levels) == 1
  @test Pathogen._level_storage(Pathogen._allocation_setup(study)) === nothing
  # A long follow-up can overflow the sum of unscaled durations even
  # though every product of a rate and an individual duration is finite.
  wide = [Pathogen._model_with(m;window=(0.,floatmax()/8)) for m in setup.models]
  @test Pathogen._level_storage(merge(setup,(models=wide,))) === nothing
  for history in (h,retime(h,first(acquisitions(h)).id,1.25))
    start = Pathogen._allocation_start(setup,history,p,scratch)
    g = only(filter(!isnothing,scratch.levels))
    active = @view g.sources[1:last(g.ends)]
    @test !isempty(active) && all(k -> Pathogen._value(g.time[k]) > 0,active)
    # Probe a different parameter, reject it, and return to the first value.
    for z in (0.2,0.7,0.2)
      q = merge(p,(;z))
      values = Pathogen._allocation_statistics(setup,history,q,start.path,start.d,scratch,:z)
      direct = Pathogen._allocation_statistics(setup,history,q)
      @test values.hazard == direct.hazard
      @test values.exposure ≈ direct.exposure rtol=1e-13
      score = Pathogen._linear_score(study,history,q,values,start.scratch.scale)
      @test score ≈ replay(model,history,q;priors=study.priors)
    end
  end
end

@testset "A marginal date pass screens jumps using report windows" begin
  n = 32
  initial = fill(:S,n)
  initial[1:2] = [:I,:R]
  risk = SourceRates(0.1,fill(0.2,n,n))
  m = ILM(Population(DataFrame(id=1:n)),SIR(risk,0.5);initial,window=(0.,8.))
  reports = [i in 3:6 ? (2.,3.,4.,6.)[i-2] : nothing for i in 1:n]
  exits = [i == 1 ? 2.5 : i == 3 ? 4.5 : nothing for i in 1:n]
  cases = CaseReports(reports;delay=(0.,1.5),removals=exits,removal_delay=(0.,0.5))
  p = InferenceProblem(m;constraints=cases)
  setup = Pathogen._case_setup(p)
  g = setup.groups
  @test g !== nothing
  @test Pathogen._case_setup(p,true).groups === nothing
  @test 1 in g.incoming[3] && 2 ∉ g.incoming[3]
  @test 1 ∉ g.incoming[6] && 6 ∉ g.incoming[3]
  @test 4 in g.entry[3] && 6 ∉ g.entry[3]
  @test 4 in g.exit[1] && 6 ∉ g.exit[1]
  h = History(m,[Event(3,:S=>:I,1.8), Event(1,:I=>:R,2.2), Event(4,:S=>:I,2.3),
                 Event(5,:S=>:I,3.1), Event(3,:I=>:R,4.2), Event(6,:S=>:I,5.8)])
  dates = Pathogen._case_dates(h,setup.roles)
  rates = Pathogen._case_rates(m,(;),dates,setup.roles)
  hazards(groups) = [isfinite(t) ? Pathogen._case_hazard(dates,rates,i,t,groups) : 0.
                     for (i,t) in enumerate(dates.acquired)]
  @test hazards(g) == hazards(nothing)
  current = hazards(g)
  function jumps(i,t,a,groups)
    pending = Tuple{Int,Float64,Float64}[]
    old = a ? dates.acquired[i] : dates.removed[i]
    ratio = Pathogen._case_jumps!(pending,current,copy(current),dates,rates,i,a,a,old,t,groups)
    return ratio,pending
  end
  for (i,t,a) in ((1,2.4,false),(4,1.6,true),(5,3.9,true),(6,4.6,true))
    @test jumps(i,t,a,g) == jumps(i,t,a,nothing)
  end
end

@testset "Temporary parents keep the public sampler's candidate and RNG order" begin
  n = 6
  initial = [:I,:S,:S,:S,:I,:S]
  candidates = [[5,4,2,1,3] for i in 1:n]
  risk = SourceRates(0.12,fill(0.4,n,n);candidates)
  model = ILM(Population(DataFrame(id=1:n)),SIR(risk,1.);initial,window=(0.,6.))
  roles = Pathogen._one_pass_edges(model.graph)
  h = History(model,[Event(3,:S=>:I,1.), Event(2,:S=>:I,2.), Event(5,:I=>:R,2.5),
                     Event(4,:S=>:I,3.), Event(6,:S=>:I,4.)])
  dates = Pathogen._case_dates(h,roles)
  fixed = Pathogen._case_model(model,roles,Pathogen._case_rates(model,(;),dates,roles))
  families = Pathogen._case_families(n)
  a = MersenneTwister(1311)
  b = copy(a)
  for _ in 1:32
    links = sample_sources(a,model,h)
    expected = zeros(Int,n)
    for link in links
      link.source === nothing || (expected[link.child.individual] = link.source.individual)
    end
    draw = (;history=h,sources=nothing)
    actual = Pathogen._case_links(b,fixed,draw,families,dates,roles)
    @test actual.parents == expected
    @test all(j -> sort(actual.children[j]) == findall(==(j),expected),1:n)
  end
  @test rand(a) == rand(b)
end

@testset "Date moves retain small changes beside cancelling exposures" begin
  # Acquisition and removal both have rate 1e20. Moving the only
  # acquisition earlier leaves their combined exposure unchanged,
  # but adds one time unit of pair exposure to the censored recipient.
  pop = Population(DataFrame(id=1:2))
  rates = SourceRates([1.e20,0.],[0. 1.; 0. 0.])
  m = TNILM(pop,SIR(rates,1.e20);initial=[:S,:S],window=(0.,3.))
  reports = CaseReports([3.,nothing];delay=(0.,3.),removals=[nothing,nothing])
  problem = InferenceProblem(m;constraints=reports)
  h = History(m,[Event(1,:S=>:I,2.)])
  next = retime(h,only(h.events).id,1.)
  work = Pathogen.LikelihoodWorkspace(m)
  p = problem.parameters
  sources = [Transmission(EpisodeID(1,only(h.events).id),nothing)]
  old = replay(m,h;sources).epidemic
  new = replay(m,next;sources).epidemic
  @test old == new
  @test Pathogen._epidemic_difference(work,m,h,p,old,next,p,new) == -1.
  draw = operator_draw(MCMC(problem),h,sources)
  for fixed in (false,true)
    move = CaseTimeSweep(condition_on_network=fixed)
    setup = Pathogen._case_setup(problem,fixed)
    for (u,expected) in ((0.5,2.), (0.25,1.))
      rng = ParticleTape([1/3,u])
      result = first(Pathogen._sweep_dates(rng,move,problem,draw,work,nothing,setup))
      @test only(result.events).time == expected
    end
  end
end

@testset "Feature proposals can change a rounded constant exposure" begin
  n = 64
  pop = Population(DataFrame(id=1:n))
  x = zeros(n,n)
  x[1,2],x[1,3] = 1.,2.
  weight(p,a) = a == 1 ? 2.0^54 : a == 2 ? p.z : 0.
  kernel = LocalRate(weight,x;parameters=:z)
  initial = fill(:S,n)
  initial[1] = :I
  m = ILM(pop,SIR(SourceRates(0.,kernel),RateFormula(:a));initial,window=(0.,1.))
  reports = CaseReports(fill(nothing,n);removals=fill(nothing,n))
  p,q = (a=1.,z=0.25),(a=1.,z=1.25)
  study = InferenceProblem(m;constraints=reports,parameters=p,
                           priors=(a=Gamma(2.,1.),z=Uniform(0.,2.)))
  h = History(m)
  for problem in (study,Pathogen._with_rate_cache(study))
    setup = Pathogen._allocation_setup(problem)
    (;path,d,scratch) = Pathogen._allocation_start(setup,h,p)
    trial = Pathogen._allocation_statistics(setup,h,q,path,d,scratch,:z)
    @test trial.exposure == d.exposure
    @test Pathogen._allocation_logratio(trial,d,problem,setup,scratch,h,p,q,:z) == -1.
    @test Pathogen._allocation_logratio(d,trial,problem,setup,scratch,h,q,p,:z) == 1.
  end
end

@testset "Disjoint SI windows fix only the order of those pairs" begin
  rng = StableRNG(8891)
  n = 132
  initial = [i <= 3 ? :I : :S for i in 1:n]
  pop = Population(DataFrame(id=1:n))
  rates = SourceRates(rand(rng,n),rand(rng,n,n))
  m = ILM(pop,SI(rates);initial,window=(0.,9.))
  # Consecutive windows touch, some windows coincide, and people
  # 100 through 132 remain at risk until the study ends.
  reports = [4 <= i < 100 ? Float64(mod1(i,8)) : nothing for i in 1:n]
  problem = InferenceProblem(m;constraints=CaseReports(reports;delay=(0.,1.)))
  events = [Event(i,:S=>:I,reports[i]-rand(rng)) for i in 4:99]
  h = History(m,events)
  for conditional in (false,true)
    setup = Pathogen._case_setup(problem,conditional)
    d = Pathogen._case_dates(h,setup.roles)
    rates = Pathogen._case_rates(m,(;),d,setup.roles;bounds=setup.bounds)
    windows = Pathogen._fixed_pressures!(setup.windows,rates.pair)
    @test windows !== nothing
    @test setup.bounds.incoming !== nothing && setup.targets === nothing
    conditional || @test setup.groups.incoming === setup.bounds.incoming
    for i in shuffle(rng,4:99)
      old,new = d.acquired[i],reports[i]-rand(rng)
      expected = Pathogen._case_survival(d,rates,i,true,true,old,new)
      @test Pathogen._si_survival(d,rates,windows,i,old,new) ≈ expected atol=1.e-12
      d.acquired[i] = new
    end
    @test Pathogen._fixed_pressures!(windows,fill(floatmax(),n,n)) === nothing
  end
  broad = CaseReports(reports;delay=(0.,9.))
  fallback = Pathogen._case_setup(InferenceProblem(m;constraints=broad))
  @test fallback.windows === fallback.bounds.incoming === nothing
end

@testset "Exposure lists cover entry, censoring and every movable endpoint" begin
  rng = StableRNG(8910)
  n = 132
  initial = fill(:S,n)
  initial[1:3] = [:I,:R,:E]
  pop = Population(DataFrame(id=1:n))
  model(r) = ILM(pop,SEIR(r,0.8,0.5);initial,window=(0.,32.))
  pair = rand(rng,n,n)
  m = model(SourceRates(0.1,pair))
  onsets = [3 <= i <= 70 ? 4. + 3*mod(i,8) : nothing for i in 1:n]
  removals = [i == 1 ? 5. : 3 <= i <= 70 && isodd(i) ? onsets[i]+4. : nothing for i in 1:n]
  constraints = CaseReports(onsets;delay=(0.,0.8),latency=(1.,2.),removals,removal_delay=(0.,0.5))
  problem = InferenceProblem(m;constraints)
  setup = Pathogen._case_setup(problem)
  (;roles,bounds,targets) = setup
  @test all(issorted,bounds.incoming)
  @test isempty(bounds.incoming[3]) # entered exposed
  @test 1 in bounds.incoming[n]    # susceptible throughout
  @test 2 ∉ bounds.incoming[n]    # entered removed
  @test 5 in bounds.incoming[n]
  @test n in targets.exit[5] && isempty(targets.exit[6])
  events = [Event(1,:I=>:R,4.8)]
  for i in 3:70
    t = onsets[i]-i/200
    i > 3 && push!(events,Event(i,:S=>:E,t-1.5))
    push!(events,Event(i,:E=>:I,t))
    isodd(i) && push!(events,Event(i,:I=>:R,t+4.))
  end
  h = History(m,events)
  d = Pathogen._case_dates(h,roles)
  rates = Pathogen._case_rates(m,(;),d,roles;bounds)
  full = Pathogen._case_rates(m,(;),d,roles)
  @test rates.pair[1,n] == full.pair[1,n] > 0.
  @test rates.pair[7,8] == 0. < full.pair[7,8]
  for e in h
    i = e.individual
    acquire = e.transition === roles.acquisition.name
    onset = e.transition === roles.onset.name
    lo,hi = Pathogen._case_bounds(d,nothing,i,acquire,onset,
                                  setup.limits[i,e.transition]...,setup.latency)
    new = lo + rand(rng)*(hi-lo)
    ref = Pathogen._case_survival(d,full,i,acquire,onset,e.time,new)
    @test Pathogen._case_survival(d,rates,i,acquire,onset,e.time,new,targets) ≈ ref atol=1.e-11
  end
  # The following rate pass sees exactly the same exposures and jumps.
  basis = (;models=[m],roles)
  path = Pathogen._case_intervals(h,roles,d,bounds.incoming)
  actual = Pathogen._allocation_statistics(basis,h,(;),path)
  direct = Pathogen._allocation_statistics(basis,h,(;))
  @test actual.exposure == direct.exposure
  @test actual.hazard == direct.hazard

  # Also prepare repeated distance levels for a multi-term rate.
  # A proposed change of shape must refresh just the affected weights.
  grid = [Float64(mod(i+j,5)) for j in 1:n, i in 1:n]
  weight = LocalRate((p,x) -> exp(-p.z*x),grid;parameters=:z)
  terms = SourceRates(0.1,RateFormula(:a)*weight + RateFormula(:b)*pair)
  p = (a=0.1,b=0.2,z=0.3)
  trial = InferenceProblem(model(terms);constraints,parameters=p,
                           priors=(a=Gamma(2.,0.1),b=Gamma(2.,0.1),z=Uniform()))
  allocation = Pathogen._allocation_setup(Pathogen._with_rate_cache(trial))
  start = Pathogen._allocation_start(allocation,h,p,nothing,d,bounds.incoming)
  @test count(!isnothing,start.scratch.levels) == 1
  q = merge(p,(z=0.7,))
  proposed = Pathogen._allocation_statistics(allocation,h,q,start.path,start.d,start.scratch,:z)
  reference = Pathogen._allocation_statistics(allocation,h,q)
  @test proposed.exposure ≈ reference.exposure rtol=1.e-13
  @test proposed.hazard == reference.hazard

  for r in (SourceRates(0.1,sparse(pair)),SourceRates(0.1,pair;candidates=[Int[] for _ in 1:n]))
    limited = Pathogen._case_setup(InferenceProblem(model(r);constraints))
    @test limited.bounds.incoming === limited.targets === nothing
  end
end

@testset "Many small rates beside a large pressure in an SI pass" begin
  n = 504
  pair = zeros(n,n)
  pair[1,2] = 1.e12
  pair[1,3:end] .= 5.e-5
  risk = SourceRates([1.e12;zeros(n-1)],pair)
  m = ILM(Population(DataFrame(id=1:n)),SI(risk);initial=fill(:S,n),window=(0.,1.))
  h = History(m,[Event(1,:S=>:I,.75)])
  score = replay(m,h).epidemic
  @test abs(score) < 2.0^40 && Pathogen._wide_case_sum(score,n)
  roles = Pathogen._one_pass_edges(m.graph)
  dates = Pathogen._case_dates(h,roles)
  rates = Pathogen._case_rates(m,(;),dates,roles)
  limits = Dict((1,roles.acquisition.name) => (0.,1.))
  @test Pathogen._wide_case_pass(score,limits,rates)
  # A poor starting value on a large roster can give a very negative
  # score even when every date move has moderate exposure.
  moderate = merge(rates,(outside=ones(n),pair=ones(n,n)))
  @test !Pathogen._wide_case_pass(-2.e6,limits,moderate)
  @test Pathogen._wide_case_pass(-2.e6,limits,merge(moderate,(recovery=fill(1.e12,n),)))
  @test Pathogen._wide_case_pass(-2.e6,limits,merge(moderate,(progression=fill(1.e12,n),)))
  @test Pathogen._wide_case_pass(-2.e6,limits,merge(moderate,(outside=fill(1.e5,n),)))
  @test Pathogen._wide_case_pass(-2.e6,limits,merge(moderate,(pair=fill(floatmax(),n,n),)))
  actual = Pathogen._wide_case_survival(m,(;),dates,rates,roles,1,true,true,.75,.25)
  @test actual ≈ -.5*(n-2)*5.e-5
  next = retime(h,only(h.events).id,.25)
  reference = Pathogen._wide_case_exposure(m,h,(;))-Pathogen._wide_case_exposure(m,next,(;))
  @test actual == Float64(reference)
end
