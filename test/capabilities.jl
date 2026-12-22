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
  @test Pathogen.model_capabilities(MCMC(m;nmax=0)).episode_counts === :fixed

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
end

@testset "An explicit pilot supports a corrected genetic parent update" begin
  n = 14
  pop = Population(DataFrame(id=1:n))
  graph = DiseaseGraph(SI)
  initial = [:I for _ in 1:n]
  initial[end-1:end] .= :S
  g = GeneticData(JC69(.4),[SequenceSample(1,n,3.,RNASeq("AC"))])
  model = EpidemicModel(PhyloILM,graph,pop,initial,(0.,3.),
                        (infection=SourceRates(.2,ones(n,n)),);genetics=g)
  fit = MCMC(model)
  path = History(graph,initial,(0.,3.),[Event(1,n-1,:infection,.5),Event(2,n,:infection,1.5)])
  links = [Transmission(EpisodeID(n-1,1),nothing),
           Transmission(EpisodeID(n,2),EpisodeID(n-1,1))]
  score = replay(model,path;sources=links)
  @test isfinite(sum(score))
  draw = Pathogen.HistoryDraw(path,NamedTuple(),links,score)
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
end
