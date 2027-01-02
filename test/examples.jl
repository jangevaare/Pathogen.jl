# Run with julia --project=docs test/examples.jl
using Pathogen, Random, StableRNGs, DataFrames, Statistics, Distributions, PhyloModels, CSV
import Pathogen: simulate!, DiseaseGraph, Transition
include("../docs/notebooks.jl")

# Replay the checked-in analyses in separate namespaces. The Jupyter job
# exercises the graphics and alt text, so the numerical checks skip figures.
function run_notebook(slug)
    withenv("PATHOGEN_FULL_RUN" => "false") do
        NotebookPages.run!(Module(gensym(:Study)), slug,
                           cell -> !haskey(cell["metadata"], "pathogen_alt"))
    end
end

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
include("../docs/examples/voyages/voyages.jl")
include("../docs/examples/admissions/outcomes.jl")

# Ask for a fresh evaluation so a stale cached score cannot verify itself.
fresh_score(fit, draw) = logtarget(fit, draw.state; components=true).components

function check_decision(fit)
    plan = fit.plan
    @assert plan.assessment.rounds > 0
    @assert plan.assessment.status in (:assessed, :ranked, :inconclusive)
    @assert plan.chains == length(fit.markov_chains) == length(plan.starts)
    @assert plan.problem.analysis_id == fit.problem.analysis_id
    @assert all(chain.draws[1].history.events == state.history.events
                for (chain, state) in zip(fit.markov_chains, plan.starts))
    estimates = posterior_estimates(fit)
    for (question, method, row) in zip(plan.questions, plan.estimators, eachrow(estimates))
        result = posterior(fit, question)
        @assert result.estimator === method === row.estimator
        @assert isequal(summary(result).estimate, row.estimate)
        @assert summary(result).draws == row.draws
    end
    return fit
end

sis = run_notebook("sis")
phylo = run_notebook("phylo")
reports = run_notebook("progression")
sources = run_notebook("attribution")
sir = run_notebook("sir")
staff = run_notebook("onsets")
tomato = run_notebook("tomato")
hagelloch = run_notebook("hagelloch")

# The notebooks travel alone. Check every embedded record against the
# archived tables so that even an edit outside a short run is covered.
function check_embedded_data()
    base = joinpath(@__DIR__, "..", "docs", "examples", "data")
    plants = CSV.read(joinpath(base, "tomato", "plant_locations.csv"), DataFrame)
    # The legacy file labels visits 1 through 7 in units of 14.
    labels = CSV.read(joinpath(base, "tomato", "infection_observations.csv"),
                      DataFrame; header=false, missingstring="NaN")[:, 1]
    days = [0, 14, 27, 42, 56, 68, 82]
    @assert tomato.days == days
    plants.detected = [ismissing(x) ? missing : days[Int(x / 14)] for x in labels]
    @assert findall(==(8), tomato.codes) == [83]
    @assert plants.x[83] == 5 && plants.y[83] == 2
    @assert tomato.new_cases == [0, 1, 12, 49, 47, 107, 111]
    @assert tomato.model.window == (27, 82)
    @assert tomato.capabilities.case_sweep
    @assert length(tomato.problem.constraints.windows) == count(!isnothing, tomato.onsets)
    for w in tomato.problem.constraints.windows
        visit = findfirst(==(w.upper), days)
        @assert w.lower == days[visit - 1]
        @assert w.upper == tomato.plants.detected[w.individual]
    end
    @assert nrow(plants) == 520 && isequal(plants, tomato.records)
    @assert count(ismissing, plants.detected) == 193
    @assert count(==(:I), tomato.initial) == 13
    @assert nrow(tomato.plants) == 42
    file(suffix) = joinpath(base, "hagelloch", "measles_hagelloch_1861_$suffix.csv")
    risks = CSV.read(file("risk_factors"), DataFrame)
    reports = CSV.read(file("observations"), DataFrame; missingstring="NaN")
    children = hcat(DataFrame(id=1:188), select(risks, :family_ID, :class, :x, :y),
                    select(reports, :prodrome, :rash, :death))
    @assert isequal(children, hagelloch.records)
    @assert nrow(unique(select(children, :x, :y))) == 56
    @assert length(unique(children.family_ID)) == 69
    @assert count(<(30), children.prodrome) == 72  # before 29 November
    @assert count(<(31), children.prodrome) == 77  # before regular visits
    @assert !hagelloch.use_chronology
    ids = sort!(collect(keys(hagelloch.chronology)))
    @assert ids == [19, 57, 71, 120, 130, 137]
    @assert children.prodrome[ids] == [21, 32, 32, 37, 31, 32]
    @assert children.rash[ids] .- getindex.(Ref(hagelloch.chronology), ids) ==
            [3, 3, 3, 4, 5, 7]
    @assert findall(>=(63), children.prodrome) == [141]  # 1 January 1862 onward
    @assert nrow(hagelloch.children) == 16
    @assert hagelloch.outside_only == [1, 5, 8, 10, 12, 14, 16]
    @assert minimum(hagelloch.answers[8].draws.value) >= length(hagelloch.outside_only)
    removed = min.(children.rash .+ 4, coalesce.(children.death, Inf))
    all_cases = CaseReports(children.prodrome; delay=(0, 3), latency=(5, 14),
                            removals=removed, removal_delay=(0, 2))
    @assert hagelloch.required_introductions(all_cases) == [141, 173, 184]
end

function check_staff_reports()
    fit = check_decision(staff.fit)
    @assert staff.daily == [1,0,4,2,3,3,10,5,0]
    @assert count(isnothing, staff.onsets) == 61
    @assert size(staff.replicated) == (9, staff.chains * staff.sweeps)
    @assert all(staff.peak .>= staff.final_day)
    @assert staff.both == ((staff.peak .>= 10) .& (staff.final_day .== 0))
    @assert staff.rate.draws.value ≈ staff.baseline.draws.value .+ 10 .* staff.increment.draws.value

    # On the artificial roster the rate for a specific onset and
    # the rate of leaving the current count differ by the number at risk.
    for row in selected_histories(fit)
        times = [event.time for event in row.state.history]
        @assert [count(t -> day-1 < t <= day, times) for day in 1:9] == staff.daily
        p = row.state.parameters
        rate = k -> p.baseline + k*p.increment
        target = sum(logpdf(staff.priors[key], p[key]) for key in keys(p))
        for (k,dt) in enumerate(diff([0.; times; 9.]))
            target -= dt * (89-k+1) * rate(k-1)
            k <= length(times) && (target += log(rate(k-1)))
        end
        @assert isapprox(logtarget(fit.problem, row.state), target; atol=1e-8)
    end
end

function check_examples()
    check_embedded_data()
    check_staff_reports()
    ExtensionLesson.cedar_court()
    for fit in (sis.fit, sis.one, sis.interaction, sis.alternative)
        check_decision(fit)
        @assert length(fit.markov_chains) == sis.chains
    end
    @assert sis.ever ≈ 0.5230703689981233
    @assert sis.infectious ≈ 0.2796013244347453
    @assert isapprox(sis.joint, 0.196409657; atol=1e-9)
    @assert any(ismissing, sis.observations.data)
    @assert all(c -> c.current.sources === nothing, sis.interaction.markov_chains)
    times = range(0, log(4); length=21)
    @assert !isempty(epidemic_trajectory(sis.interaction; times))

    one = phylo.exact(:one)
    @assert one.ever ≈ 0.5230703689981233
    @assert one.infectious ≈ 0.2796013244347453
    @assert one.from_A ≈ 0.1355384784237799
    @assert one.intermediary ≈ one.from_A / 2
    check_decision(phylo.fit)
    @assert phylo.exact(:different).intermediary < one.intermediary < phylo.exact(:match).intermediary
    for run in values(phylo.particles_by_evidence)
        @assert sum(run.weights) ≈ 1
        @assert run.plan.assessment.rounds > 0
        @assert run.plan.starts === nothing
        @assert all(d -> d.score ≈ fresh_score(run.fit, d), run.draws)
    end

    foreach(check_decision, (reports.fixed, reports.fit))
    @assert reports.burden.always_defined
    @assert summary(posterior(reports.fit, reports.burden)).occurrence_mcse == 0
    @assert hasproperty(first(reports.fit.markov_chains).current.parameters, :severe)
    @assert only(reports.fixed.plan.questions) === first(reports.fit.plan.questions)
    @assert isempty(reports.fixed.problem.priors)
    @assert haskey(reports.fit.problem.priors, :severe)

    @assert sources.probabilities ≈ [0.495, 0.005, 0.495, 0.005]
    for fit in (sources.marginal_fit, sources.fit)
        check_decision(fit)
        dates = history_draws(fit, 1).first_time
        @assert Set(dates) == Set([1., 2.])
    end
    @assert first(sources.marginal_fit.markov_chains).current.sources === nothing
    @assert length(first(sources.fit.markov_chains).current.sources) == 2
    d = first(sources.fit.markov_chains).current
    @assert !isempty(outbreak_measures(d.history))
    @assert length(reports.course_history.initial) == 40
    check_decision(sir.fit)
    for study in (tomato, hagelloch)
        @assert study.plan.strategy in (:case_pass, :case_sources)
        @assert first(study.plan.moves) isa CaseTimeSweep
        rates = last(study.plan.moves)
        @assert rates isa RateAllocation
        @assert Set(study.plan.assessment.sampler.rate_passes) == Set((2, 6))
        @assert rates.passes in (2, 6)
        walks = filter(row -> row.walk_attempts > 0, move_diagnostics(study.fit; include_walks=true))
        @assert nrow(walks) == study.chains
        # Each pass proposes the exponent once. Independent proposals are
        # excluded from the Gaussian walk counts.
        @assert all(row -> row.attempts < row.walk_attempts <= rates.passes * row.attempts, eachrow(walks))
        @assert all(walks.walk_accepted .<= walks.walk_attempts)
        @assert all(iszero, study.plan.assessment.sampler.timing.untouched_dates)
        @assert all(answer -> length(answer.draws.value) == 200, study.answers)
        @assert study.checks[end].estimator == study.source.estimator
        # Saved rows are in chain order. Reshape them independently of
        # the two standalone notebooks' grouping by chain identifier.
        for (answer, row) in zip(study.answers, study.checks)
            answer.outcome === :continuous || continue
            x = reshape(Float64.(answer.draws.value), study.sweeps, study.chains)
            rank = study.Diagnostics.ess_rhat(x; kind=:rank)
            @assert isequal((row.bulk_ess, row.rank_rhat), (rank.ess, rank.rhat))
            @assert isequal(row.tail_ess, study.Diagnostics.ess(x; kind=:tail))
        end
        @assert sum(source_ranking(study.source).probability) ≈ 1
    end
    # Plants 2 and 27 were already infectious and their distances differ
    # by a factor of two. The other sources cancel in the per-draw ratio.
    near = posterior(tomato.fit, InfectedBy(1, 27; estimator=:conditional))
    @assert near.draws.value ≈ exp2.(tomato.exponent.draws.value) .* tomato.source.draws.value
    # Children 5 and 3 are 2.5 metres apart on one axis and 20 on the other.
    spatial_scale, distance_exponent = hagelloch.answers[3:4]
    @assert hagelloch.from_5.draws.value ≈ spatial_scale.draws.value .*
            hypot(2.5, 20.0) .^ (-distance_exponent.draws.value)
    # Children 1 and 2 have identical contact rates to child 3 whenever
    # both are infectious, even if the pilot chose to count sampled links.
    a, b = [posterior(hagelloch.fit, InfectedBy(3, j; estimator=:conditional)).draws.value
            for j in (1, 2)]
    eligible = (a .> 0) .& (b .> 0)
    @assert any(eligible) && a[eligible] ≈ b[eligible]
    # The pilot may integrate over dates. Only the sampled status must
    # agree draw for draw with the indicator for acquisition by day 49.
    sampled = posterior(tomato.fit, InfectiousAt(1, 49; estimator=:draw))
    @assert sampled.draws.value == (tomato.acquired.draws.value .<= 49)
    @assert tomato.by_day_49(0) ≈ summary(sampled).estimate
    @assert all(p -> 0 <= p <= 1, tomato.status.draws.value)
    # Reaching the threshold at one instant implies reaching it at
    # some time, even if the peak was between daily grid points.
    reached = mean(hagelloch.peak_height.draws.value .>= hagelloch.threshold)
    @assert 0 <= hagelloch.on_day_36 <= reached + 1e-12
    @assert all(t -> first(hagelloch.window) <= t <= last(hagelloch.window),
                hagelloch.peak_time.draws.value)
    @assert all(d -> 42 <= d <= 56, tomato.acquired.draws.value)
    @assert tomato.by_day_49(0) <= tomato.by_day_49(3) <= tomato.by_day_49(7) == 1
    @assert all(d -> 12 <= d <= 24, hagelloch.acquired.draws.value)
    @assert all(c -> isnothing(c.current.sources), tomato.fit.markov_chains)
    @assert all(c -> length(c.current.sources) == 16, hagelloch.fit.markov_chains)
    for fit in (hagelloch.fit, tomato.fit, sir.alternative)
        if fit.plan !== nothing
            check_decision(fit)
            @assert nrow(fit.plan.assessment.sampler.timing) >= 2
        end
        draw = first(fit.markov_chains).current
        @assert logtarget(fit, draw.state) ≈ sum(draw.components)
    end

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
    @assert all(d -> d.score ≈ fresh_score(contact.fit,d), run.draws)
    crowded = CompetingSources.contact(contacts=14)
    short = ResampleSources((2,3); proposals=4)
    pooled = annealed_smc(StableRNG(733), crowded.fit, crowded.plan; history=crowded.history,
                          particles=6, sweeps=1, source_block=short)
    @assert all(pooled.stages.pooled .== 6)
    @assert all(d -> d.score ≈ fresh_score(crowded.fit,d), pooled.draws)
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
        @assert draw.score ≈ fresh_score(single, draw)
    end
    # In the planner's recorded outbreak, A's two sequences belong to
    # different episodes. The dates stay fixed as the rates change.
    complete = Plans.fit(:phylo, :complete)
    plan = sampling_plan(complete, InfectedBy(3,2))
    start!(StableRNG(212), complete; history=Plans.recorded())
    iterate!(complete, 2, plan)
    latest = only(complete.markov_chains).current
    @assert isfinite(sum(latest.score)) && latest.score ≈ fresh_score(complete,latest)

    # Person 60 has negative swabs eight days apart. In a short run
    # the first positive period can be absent from every sampled path.
    pairs_fit = HouseholdPCR.individual_fit(; seed=801, chains=1)
    iterate!(pairs_fit, 4; moves=HouseholdPCR.moves(), save_every=2)
    questions = (EverInfected(60),
                 InfectiousAt(60; time=4),
                 InfectedBy(60, 59))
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
                c.current.score ≈ fresh_score(sensors,c.current) for c in sensors.markov_chains)
    @assert UncertainDates.exact_mean() ≈ 0.6233647543326308
    rt, cohorts = UncertainDates.summaries(UncertainDates.fit_dates(; sweeps=3))
    @assert rt.local_cases[2] ≈ cohorts.realized_R[1]
    @assert cohorts.nonempty[2] + cohorts.nonempty[3] ≈ 1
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
        @assert d.score ≈ fresh_score(ward, d)
    end
    voyage = VoyageReports.voyages()[10,:]
    @assert VoyageReports.compare(voyage; threshold=2).eligible ≈ 1
    @assert VoyageReports.compare(voyage).after ≈ 0.004993782818634012
    @assert VoyageReports.compare(voyage; odds_ratio=1.5).after ≈ 0.95536119
    println("Short example checks passed")
end

if abspath(PROGRAM_FILE) == @__FILE__
    check_examples()
end
