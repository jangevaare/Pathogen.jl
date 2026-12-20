# A short executable check of the examples, including the Plots recipes.
# Run with GKSwstype=100 julia --project=docs test/examples.jl
using Pathogen, Random, Plots, StableRNGs

include("../docs/examples/sis/sis_visits.jl")
include("../docs/examples/progression/severity_reports.jl")
include("../docs/examples/attribution/attribution.jl")
include("../docs/examples/progression/custom_course.jl")
include("../docs/examples/hagelloch/hagelloch_ilm.jl")
include("../docs/examples/phylo/slice_risk.jl")
include("../docs/examples/dates-and-parents/two_sources.jl")
include("../docs/examples/dates-and-parents/reconstruct.jl")

function check_examples()
    sis = sis_visits(; data_rng=StableRNG(618), sweeps=100, warmup=25)
    @assert length(sis.interaction.markov_chains) == 4
    @assert any(ismissing, sis.observations.data)
    @assert all(c -> c.current.sources === nothing, sis.interaction.markov_chains)
    times = range(0, log(4); length=21)
    @assert length(plot(sis.interaction, times; burnin=26).series_list) == 2
    @assert length(plot(sis.interaction, :I, times; burnin=26, thin=5).series_list) == 1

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

    @assert TwoSources.compare().posterior ≈ 0.90462869627458
    @assert TwoSources.compare(; differences=6).posterior < 0.15
    genetics = DatesAndParents.run_fit(; warmup=1, sweeps=3, every=1, chains=1)
    records = DatesAndParents.records(genetics)
    @assert nrow(records) == 3 * 30
    @assert nrow(DatesAndParents.check_reconstruction(records)) == 30
    @assert sum(DatesAndParents.case_summary(records, 1).delay) ≈ 1
    println("Short example checks passed")
end

if abspath(PROGRAM_FILE) == @__FILE__
    check_examples()
end
