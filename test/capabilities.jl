@testset "Planning capabilities preserve differences in the evidence" begin
  pop = Population(DataFrame(id=1:4, age=[15,42,36,10], household=[1,1,2,missing]))
  graph = DiseaseGraph(:SIS)
  initial = [:I,:S,:S,:S]
  contact_calls = Ref(0)
  contact(p,pop,i,j,states,k) = (contact_calls[] += 1; .4)
  pressure = SourceRates(.1,contact;candidates=[[1],[1,3],[2],Int[]])
  m = EpidemicModel(TNILM,graph,pop,initial,(0.,2.),
                    (acquire=pressure,recover=.5);changes=[1.])
  visits = VisitSchedule([(2,.5),(2,1.5),(3,1.5),(4,.5)];sensitivity=.9,specificity=.8)
  reports = DelayedReports([:acquire],Dict(2=>[(0.,.5),(1.,2.)],3=>[(0.,2.)]);
                           delay=Uniform(0.,1.),detection=.7,recurrent=true)
  data = ([true,false,missing,false],[Report(3,1.25)])
  fit = MCMC(m,IndependentObservations(visits,reports),data;hidden=[2,3,4])
  capabilities = Pathogen.model_capabilities(fit)
  @test capabilities.recurrence
  @test capabilities.episode_counts === :potentially_variable
  @test capabilities.source_integration === :independent
  @test capabilities.linked_moves && capabilities.retained_sources
  @test capabilities.exact_status_people == 0
  @test capabilities.conditional_path
  @test Pathogen.model_capabilities(fit;max_grid=1).fixed_boundaries_exceed_grid
  @test Pathogen.model_capabilities(MCMC(m;hidden=Int[])).episode_counts === :fixed
  @test capabilities.potentially_movable_dates
  capped = model_capabilities(MCMC(m;nmax=0))
  @test capped.episode_counts === :fixed && !capped.potentially_movable_dates
  absorbing = ILM(pop,SI,(infection=.5,);initial=initial,window=(0.,2.))
  @test !model_capabilities(MCMC(absorbing;hidden=[1])).potentially_movable_dates

  profile = Pathogen.outbreak_profile(fit;household=:household)
  @test ismissing(profile.pilot) && isempty(fit.markov_chains)
  @test ismissing(profile.observed.fixed_followup_case_count)
  @test profile.observed.reported_people == 1
  @test profile.observed.report_date_span == (1.25,1.25)
  @test first(profile.observed.visits).tested_people == 2
  @test first(profile.observed.visits).positive == 1
  @test first(profile.observed.visits).negative == 2
  @test first(profile.observed.visits).missed == 1
  @test first(profile.observed.reports).coverage_fraction == 3.5/8
  @test first(profile.observed.reports).onset_detection == .7
  @test profile.declared.source_origins_upper_bound == 3
  @test profile.declared.households.people == 3
  @test profile.declared.households.size.maximum == 2
  @test :age in profile.declared.covariates
  @test_throws ArgumentError Pathogen.outbreak_profile(fit;household=:unknown)
  @test contact_calls[] == 0

  rec = Pathogen._planning_recommendation(fit,capabilities,profile,())
  @test rec.path_attempts == 2
  @test rec.source_proposals === nothing
  @test any(s -> occursin("56%",s),rec.notes)

  total = EpidemicModel(ILM,graph,pop,initial,(0.,2.),
                        (acquire=.5,recover=RateFormula(:gamma)))
  marginal = MCMC(total,visits,first(data);hidden=[2,3],parameters=(gamma=.5,),
                  priors=(gamma=Gamma(2.,1.),))
  cap = Pathogen.model_capabilities(marginal)
  @test cap.source_integration === :unavailable
  @test !cap.retained_sources && !cap.linked_moves
  @test cap.exact_status_people == 2
  @test cap.exact_rate_blocks == [(:gamma,)]
  @test ismissing(Pathogen.outbreak_profile(marginal).declared.source_origins_upper_bound)

  no_cases = MCMC(m)
  path = History(graph,initial,(0.,2.))
  links = Transmission[]
  draw = Pathogen.HistoryDraw(path,NamedTuple(),links,replay(m,path;sources=links))
  pilot = Pathogen.outbreak_profile(no_cases;pilot_draws=(draw,)).pilot
  @test pilot.peak_infectious.maximum == 1
  @test pilot.introduction_count.median == 0
  @test ismissing(pilot.mean_origins_per_acquisition)

  marginal_path = History(graph,initial,(0.,2.),[Event(1,2,:acquire,.75)])
  p = (gamma=.5,)
  marginal_draw = Pathogen.HistoryDraw(marginal_path,p,nothing,replay(total,marginal_path,p))
  estimates = Pathogen.outbreak_profile(marginal;pilot_draws=(marginal_draw,),household=:household).pilot
  @test estimates.peak_infectious_fraction.median == .5
  @test ismissing(estimates.generation_links)
  @test ismissing(estimates.mean_generation_interval)
  @test ismissing(estimates.within_household_fraction)
end

@testset "An explicit pilot supports a corrected genetic parent update" begin
  n = 14
  pop = Population(DataFrame(id=1:n))
  graph = DiseaseGraph(SI)
  initial = [:I for _ in 1:n]
  initial[end-1:end] .= :S
  g = GeneticData(JC69(.4))
  samples = [SequenceSample(1,n,3.,RNASeq("AC"))]
  model = EpidemicModel(PhyloILM,graph,pop,initial,(0.,3.),
                        (infection=SourceRates(RateFormula(:outside),ones(n,n)),);genetics=g)
  fit = MCMC(model;samples=samples,parameters=(outside=.2,))
  path = History(graph,initial,(0.,3.),[Event(1,n-1,:infection,.5),Event(2,n,:infection,1.5)])
  links = [Transmission(EpisodeID(n-1,1),nothing),
           Transmission(EpisodeID(n,2),EpisodeID(n-1,1))]
  score = replay(model,path,(outside=.2,);sources=links,samples=samples)
  @test isfinite(sum(score))
  draw = Pathogen.HistoryDraw(path,(outside=0.,),links,score)
  cap = Pathogen.model_capabilities(fit)
  @test !cap.recurrence
  @test cap.source_integration === :conditional_on_other_links
  @test cap.exact_status_people == 0
  unobserved = Pathogen.outbreak_profile(fit)
  @test ismissing(unobserved.pilot)
  @test Pathogen._planning_recommendation(fit,cap,unobserved,()).source_proposals === nothing

  prof = Pathogen.outbreak_profile(fit;pilot_draws=(draw,))
  @test prof.pilot.draws == 1
  @test prof.pilot.followup_cases.median == 2
  @test prof.pilot.peak_infectious.maximum == n
  @test prof.pilot.acquisition_span.median == 1.
  @test prof.pilot.mean_origins_per_acquisition.median == 13.5
  @test prof.pilot.mean_generation_interval.median == 1.
  @test prof.pilot.introduction_count.median == 1
  @test prof.observed.sequences.roster_fraction == 1/n
  @test prof.observed.sequences.finite_date_span == (3.,3.)
  rec = Pathogen._planning_recommendation(fit,cap,prof,(InferenceQuestion(:source,n,n-1),))
  @test rec.path_attempts == 7
  @test rec.source_proposals == 4
  @test any(s -> occursin("13.5",s),rec.notes)
  @test isempty(fit.markov_chains)
end

@testset "Outbreak contrasts and link coverage across pilot draws" begin
  household = [1,1,2,missing]
  pop = Population(DataFrame(id=1:4,household=household))
  same_home = [coalesce(a == b,false) for a in household, b in household]
  graph = DiseaseGraph(:SIS)
  initial = [:I,:S,:S,:S]
  window = (0.,2.)
  pair = RateFormula(:base) + RateFormula(:extra_home)*same_home
  model = EpidemicModel(TNILM,graph,pop,initial,window,
                        (acquire=SourceRates(.1,pair),recover=.5))
  first_parameters, second_parameters = (base=.25,extra_home=.25), (base=.25,extra_home=.75)
  fit = MCMC(model;parameters=first_parameters,priors=(extra_home=Uniform(0.,1.),))
  path = History(graph,initial,window,[Event(1,2,:acquire,.25),Event(2,3,:acquire,.75),
                                       Event(3,4,:acquire,1.25)])
  links = [Transmission(EpisodeID(2,1),EpisodeID(1,0)),
           Transmission(EpisodeID(3,2),EpisodeID(2,1)),
           Transmission(EpisodeID(4,3),EpisodeID(2,1))]
  empty_path, empty_links = History(graph,initial,window), Transmission[]
  first_draw = Pathogen.HistoryDraw(path,first_parameters,links,
                                    replay(model,path,first_parameters;sources=links))
  second_draw = Pathogen.HistoryDraw(empty_path,second_parameters,empty_links,
                                     replay(model,empty_path,second_parameters;sources=empty_links))
  draws = (first_draw,second_draw)
  contrasts = (household_rate_ratio = p -> 1 + p.extra_home/p.base,
               defined_once = p -> p.extra_home > .5 ? p.extra_home : missing)
  pilot = Pathogen.outbreak_profile(fit;pilot_draws=draws,household=:household,
                                   covariate_contrasts=contrasts).pilot
  @test pilot.covariate_contrasts.household_rate_ratio == (median=3.,minimum=2.,maximum=4.,n=2)
  @test pilot.covariate_contrasts.defined_once.n == 1
  @test pilot.peak_infectious_fraction == (median=.625,minimum=.25,maximum=1.,n=2)
  @test pilot.internal_links.maximum == 3
  @test pilot.generation_links.maximum == 2
  @test pilot.mean_generation_interval.median == .75
  @test pilot.mean_generation_interval.n == 1
  @test pilot.known_household_links.maximum == 2
  @test pilot.within_household_fraction.median == .5
  @test pilot.within_household_fraction.n == 1
end

@testset "Compact courses provide fixed case counts and SIR eligibility" begin
  pop = Population(DataFrame(id=1:4))
  constant = (p,pop,i) -> 1.
  rf = RiskFunctions{SIR}((p,pop,i) -> p[1],constant,(p,pop,i,j) -> 1.,constant,constant)
  priors = RiskPriors{SIR}(UnivariateDistribution[Uniform(.1,1.)],
                           (UnivariateDistribution[] for _ in 1:4)...)
  dates = EventObservations{SIR}([-Inf,2.,3.,NaN],[6.,7.,8.,NaN])
  fit = MCMC(dates,EventExtents{SIR}(1.,2.),pop,[:I,:S,:S,:S],rf,priors)
  cap = Pathogen.model_capabilities(fit)
  prof = Pathogen.outbreak_profile(fit)
  @test cap.conditioning === :legacy && cap.episode_counts === :fixed
  @test cap.exact_sir_dates && cap.linked_moves
  @test cap.potentially_movable_dates
  @test cap.exact_sir_table_bytes == 4^2 * sizeof(Float64)
  @test !cap.conditional_path && !cap.recurrence
  @test prof.observed.fixed_followup_case_count == 2
  @test prof.observed.entry_infectious == 1
  @test prof.observed.report_date_span == (2.,3.)
  @test prof.observed.dated_removals == 3
  @test ismissing(prof.declared.window) && ismissing(prof.pilot)
  rec = Pathogen._planning_recommendation(fit,cap,prof,())
  @test rec.path_attempts === nothing
  @test rec.event_batches == 1

  tied = EventObservations{SIR}([-Inf,2.,NaN,NaN],[NaN,2.,NaN,NaN])
  pinned = MCMC(fit;event_observations=tied,event_extents=EventExtents{SIR}(0.,2.))
  @test !model_capabilities(pinned).potentially_movable_dates

  latent = RiskFunctions{SEI}(constant,constant,(p,pop,i,j) -> 1.,constant,constant)
  fixed = RiskPriors{SEI}((UnivariateDistribution[] for _ in 1:5)...)
  onset = EventObservations{SEI}([1.,NaN,NaN,NaN])
  for first_state in (:E,:S)
    sei = MCMC(onset,EventExtents{SEI}(1.,0.),pop,[first_state,:S,:S,:S],latent,fixed)
    @test model_capabilities(sei).potentially_movable_dates == (first_state === :S)
  end
end
