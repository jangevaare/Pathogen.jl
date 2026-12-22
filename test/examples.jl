# A short executable check of the examples, including the Plots recipes.
# Run with GKSwstype=100 julia --project=docs test/examples.jl
using Pathogen, Random, Plots, StableRNGs

include("../docs/examples/sis/sis_visits.jl")
include("../docs/examples/sis/sequence_visits.jl")
include("../docs/examples/progression/severity_reports.jl")
include("../docs/examples/attribution/attribution.jl")
include("../docs/examples/progression/custom_course.jl")
include("../docs/examples/hagelloch/hagelloch_ilm.jl")
include("../docs/examples/phylo/slice_risk.jl")
include("../docs/examples/dates-and-parents/two_sources.jl")
include("../docs/examples/dates-and-parents/competing_sources.jl")
include("../docs/examples/dates-and-parents/reconstruct.jl")
include("../docs/examples/dates-and-parents/link_check.jl")
include("../docs/examples/dates-and-parents/trees.jl")
include("../docs/examples/plans/questions.jl")
include("../docs/examples/extensions/extensions.jl")
include("../docs/examples/plans/panels.jl")
include("../docs/examples/households/pairs.jl")
include("../docs/examples/contacts/weights.jl")
include("../docs/examples/reproduction/uncertain.jl")
include("../docs/examples/reproduction/curves.jl")
include("../docs/examples/voyages/voyages.jl")
include("../docs/examples/admissions/outcomes.jl")

function check_examples()
    ExtensionLesson.cedar_court()
    sis = sis_visits(; data_rng=StableRNG(618), sweeps=100, warmup=25)
    @assert length(sis.interaction.markov_chains) == 4
    @assert any(ismissing, sis.observations.data)
    @assert all(c -> c.current.sources === nothing, sis.interaction.markov_chains)
    times = range(0, log(4); length=21)
    @assert length(plot(sis.interaction, times; burnin=26).series_list) == 2
    @assert length(plot(sis.interaction, :I, times; burnin=26, thin=5).series_list) == 1

    one = ContactSequences.exact(:one)
    @assert one.ever ≈ 0.5230703689981233
    @assert one.infectious ≈ 0.2796013244347453
    @assert one.from_A ≈ 0.1355384784237799
    @assert one.intermediary ≈ one.from_A / 2
    matching = ContactSequences.estimate(:match; particles=12)
    @assert ContactSequences.exact(:different).intermediary < one.intermediary < matching.reference.intermediary
    @assert sum(matching.run.weights) ≈ 1
    @assert all(d -> d.score ≈ replay(matching.run.fit,d),matching.run.draws)

    reports = severity_reports(; sweeps=100)
    @assert hasproperty(first(reports.uncertain.markov_chains).current.parameters, :severe)
    @assert isempty(reports.fixed.problem.priors)
    @assert haskey(reports.uncertain.problem.priors, :severe)

    sources = attribution(; sweeps=100)
    @assert first(sources.marginal.markov_chains).current.sources === nothing
    @assert length(first(sources.joint.markov_chains).current.sources) == 2
    d = first(sources.joint.markov_chains).current
    @assert !isempty(plot(d.history, d.sources).series_list)
    @assert length(plot(:severe, reports.uncertain).series_list) == length(reports.uncertain.markov_chains)
    @assert length(custom_course().series_list) == 9

    migration = hagelloch_ilm()
    fit = migration.fit
    sim = Simulation(ILM, fit.population, fit.starting_states,
                     fit.risk_functions, last(first(fit.markov_chains).risk_parameters))
    simulate!(MersenneTwister(304), sim; tmax=10.0)
    @assert length(plot(sim, 5.0).series_list) == 4
    @assert length(plot(sim, 5.0; show_states=false).series_list) == 1
    @assert isempty(plot(sim, 5.0; show_individuals=false).series_list)

    legacy = slice_example()
    chain = first(legacy.markov_chains)
    @assert last(chain.log_posterior) ≈ sum(replay(legacy, chain))
    @assert last(chain.transmission_network) isa TransmissionNetwork

    for scenario in (:local,:outside)
        example = CompetingSources.example(scenario;chains=1)
        @assert first(CompetingSources.check(example)) ≈ example.probability
        @assert CompetingSources.summed(example;particles=1).estimate ≈ example.probability
    end
    # Independent integration of the time when an unobserved contact
    # could have become infectious, including no infection during follow-up.
    ref = CompetingSources.contact_exact()
    @assert ref.early_without_sequences ≈ 0.25856790540770175
    @assert ref.early ≈ 0.40973121665061574
    @assert ref.ever ≈ 0.6421341925118531
    @assert ref.both ≈ 0.20388490046377925
    @assert ref.log_normalizer ≈ -25.953112575648372
    contact = CompetingSources.contact()
    group = ResampleSources((2,3))
    run = annealed_smc(StableRNG(441), contact.fit, contact.plan; history=contact.history,
                       particles=8, sweeps=1, source_block=group)
    p = particle_estimate(CompetingSources.both_from_a, run; source_block=group)
    before_c = particle_estimate(CompetingSources.early, run)
    @assert p.estimate ≈ before_c.estimate * (ref.both / ref.early)
    @assert all(d -> d.score ≈ replay(contact.fit,d), run.draws)
    crowded = CompetingSources.contact(contacts=14)
    short = ResampleSources((2,3); proposals=4)
    pooled = annealed_smc(StableRNG(733), crowded.fit, crowded.plan; history=crowded.history,
                          particles=6, sweeps=1, source_block=short)
    @assert all(pooled.stages.pooled .== 6)
    @assert all(d -> d.score ≈ replay(crowded.fit,d), pooled.draws)
    # The extra contacts have no descendants in common. The sum over
    # the whole table gives the same conditional probability as before.
    full = ResampleSources((2,3); max_assignments=256)
    conditional = particle_estimate(CompetingSources.both_from_a,pooled; source_block=full)
    before = particle_estimate(CompetingSources.early,pooled)
    @assert conditional.estimate ≈ before.estimate * (ref.both/ref.early)
    @assert TwoSources.compare().posterior ≈ 0.90462869627458
    @assert TwoSources.compare(; differences=6).posterior < 0.15
    genetics = DatesAndParents.run_fit(; warmup=1, sweeps=3, every=1, chains=1)
    trees = FixedTrees.table(genetics)
    @assert trees.sweep == [0, 4]
    @assert all(t -> endswith(t, ";") && count(==(':'),t) >= 30, trees.tree)
    records = DatesAndParents.records(genetics)
    @assert nrow(records) == 3 * 30
    checked = DatesAndParents.check_reconstruction(records)
    @assert nrow(checked) == 30
    links = LinkCheck.scores(records, [6,19,23])
    @assert size(links.matches) == size(links.support) == (3,1)
    @assert sum(links.support)/3 ≈ sum(checked.support[.!checked.introduction])/27
    @assert sum(DatesAndParents.case_summary(records, 1).delay) ≈ 1
    # Mask the other 29 sequences but keep all their acquisition windows.
    single = DatesAndParents.run_fit(; sequenced=[19], warmup=1, sweeps=2, every=1, chains=1)
    @assert nrow(DatesAndParents.records(single)) == 2 * 30
    for draw in only(single.markov_chains).draws
        @assert draw.score.genetic ≈ -10_000 * log(4)
        @assert draw.score ≈ replay(single, draw)
    end
    # In the planner's recorded outbreak, A's two sequences belong to
    # different episodes. The dates stay fixed as the rates change.
    complete = Plans.fit(:phylo, :complete)
    plan = sampling_plan(complete, InferenceQuestion(:source,3,2))
    start!(StableRNG(212), complete; history=Plans.recorded())
    iterate!(complete, 2, plan)
    latest = only(complete.markov_chains).current
    @assert isfinite(sum(latest.score)) && latest.score ≈ replay(complete,latest)

    # Person 60 has negative swabs eight days apart. In a short run
    # the first positive period can be absent from every sampled path.
    pairs_fit = HouseholdPCR.individual_fit(; seed=801, chains=1)
    iterate!(pairs_fit, 4; moves=HouseholdPCR.moves(), save_every=2)
    questions = (InferenceQuestion(:ever, 60),
                 InferenceQuestion(:infectious, 60; time=4),
                 InferenceQuestion(:source, 60, 59))
    panel = posterior_estimates(pairs_fit, sampling_plan(pairs_fit, questions...))
    @assert 0 < panel.estimate[2] <= panel.estimate[1] < 1
    @assert ismissing(panel.estimate[3]) == iszero(panel.occurrence[3])

    records = PanelStudy.panel(n=8, days=3).records
    for strategy in (:forward, :conditional)
        fit = PanelStudy.initialize(records)
        plan = sampling_plan(fit, PanelStudy.questions()...; strategy, path_attempts=6)
        @assert last(plan.moves) isa RateGibbs
        iterate!(fit, 1, plan; save_every=0)
        iterate!(fit, 12, plan)
        @assert sort(move_diagnostics(fit).attempts) == [fill(13,4); fill(78,4)]
        x = PanelStudy.series(fit)
        @assert size(x.ever) == (12,4)
        @assert vec(x.ever) == history_draws(fit,7).acquired
        @assert vec(x.episodes) == sum(history_draws(fit,i).episodes for i in 1:8)
        @assert vec(x.prevalence) == sum(history_draws(fit,i).infectious for i in 1:8) ./ 8
        @assert length(PanelStudy.diagnostics(fit).estimate) == 5
    end

    @assert ContactMeasures.exact() ≈ 0.48109274229872107
    sensors, rates = ContactMeasures.fit_rates(; draws=3)
    @assert only(rates.moves) isa RateGibbs
    @assert all(c.current.sources === nothing &&
                c.current.score ≈ replay(sensors,c.current) for c in sensors.markov_chains)
    @assert UncertainDates.exact_mean() ≈ 0.6233647543326308
    rt, cohorts = UncertainDates.summaries(UncertainDates.fit_dates(; sweeps=3))
    @assert rt.local_cases[2] ≈ cohorts.realized_R[1]
    @assert cohorts.nonempty[2] + cohorts.nonempty[3] ≈ 1
    # Draw one point per estimable window or nonempty cohort.
    points(p) = sort([v for s in p.series_list if s[:seriestype] == :scatter for v in s[:x]])
    @assert points(ReproductionFigures.instantaneous(rt)) == rt.right[rt.status .== :ok]
    @assert points(ReproductionFigures.cohorts(cohorts)) == cohorts.right[cohorts.nonempty .> 0]
    # Keep the patients still admitted at the change point in the first exposure.
    split = WardOutcomes.exact_means(; change=2)
    @assert split.share ≈ 92/101 && split.later_share ≈ 63/154
    @assert split.total ≈ 0.238480370451 && split.later_total ≈ 0.210002482970
    early = WardOutcomes.timing_check(2)
    @assert (early.observed,early.lower,early.upper) == (91,53,68)
    for change in (nothing,2)
        ward = WardOutcomes.build(; change, chains=1)
        iterate!(ward, 2; moves=WardOutcomes.moves(change))
        d = only(ward.markov_chains).current
        @assert d.score ≈ replay(ward, d)
    end
    voyage = VoyageReports.voyages()[10,:]
    @assert VoyageReports.compare(voyage; threshold=2).eligible ≈ 1
    @assert VoyageReports.compare(voyage).after ≈ 0.004993782818634012
    @assert VoyageReports.compare(voyage; odds_ratio=1.5).after ≈ 0.95536119
    println("Short example checks passed")
end

if abspath(PROGRAM_FILE) == @__FILE__
    check_examples()
    include("../docs/examples/plans/check_question_diagnostics.jl")
end
