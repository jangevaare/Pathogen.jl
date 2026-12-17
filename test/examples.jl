# A short executable check of the examples, including the Plots recipes.
# Run with GKSwstype=100 julia --project=docs test/examples.jl
using Pathogen, Random, Plots, StableRNGs

include("../examples/SIS Simulation and Inference/sis_visits.jl")
include("../examples/Disease Progression and Reporting/severity_reports.jl")
include("../examples/Source Attribution/attribution.jl")
include("../examples/Disease Progression and Reporting/custom_course.jl")
include("../examples/1861 Hagelloch Measles/hagelloch_ilm.jl")
include("../examples/PhyloILM SIR Simulation/slice_risk.jl")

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
    @assert length(custom_course().series_list) == 9

    migration = hagelloch_ilm()
    fit = migration.fit
    sim = Simulation(ContinuousTimeILM, fit.population, fit.starting_states,
                     fit.risk_functions, last(first(fit.markov_chains).risk_parameters))
    simulate!(MersenneTwister(304), sim; tmax=10.0)
    @assert length(plot(sim, 5.0).series_list) == 4
    @assert length(plot(sim, 5.0; show_states=false).series_list) == 1
    @assert isempty(plot(sim, 5.0; show_individuals=false).series_list)

    legacy = slice_example()
    chain = first(legacy.markov_chains)
    @assert last(chain.log_posterior) ≈ sum(replay(legacy, chain))
    @assert last(chain.transmission_network) isa TransmissionNetwork
    println("Short example checks passed")
end

if abspath(PROGRAM_FILE) == @__FILE__
    check_examples()
end
