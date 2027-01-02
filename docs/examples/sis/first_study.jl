module TwoPersonStudy

using Pathogen, DataFrames, Random

if !isdefined(@__MODULE__, :StudyTools)
    include("../study_tools.jl")
end

function study()
    people = Population(DataFrame(name=["A", "B"]))
    last_visit = log(4.0)
    known_time = 0.6762752085397787

    disease = DiseaseProcess(:S, :I; infectious=[:I])
    disease[:S, :I] = Acquisition(SourceRates(0.5, [0.0 1.0; 1.0 0.0]))
    disease[:I, :S] = 0.5

    visits = VisitSchedule([(1, last_visit/3), (1, 2 * last_visit/3), (1, last_visit)];
        sensitivity=0.8, specificity=0.9, missed=[false, true, false])

    model = ILM(people, disease; initial=[:S, :S], window=(0.0, last_visit),
                observations=visits)

    # A simulation and a fit use the same process and measurement law.
    data_rng = MersenneTwister(51)
    sim = simulate!(data_rng, Simulation(model))
    synthetic = observe(data_rng, sim)

    # Fit the observations from the study. Only B's complete path is fixed.
    records = HistoryObservations(model, [false, missing, false])
    fixed_paths = Dict(2 => [Event(2, :S => :I, known_time)])
    problem = InferenceProblem(records; fixed_paths)

    questions = (EverInfected(1), InfectiousAt(1, last_visit), InfectionDate(1),
                 InfectedBy(2, 1), InfectedBy(1, 2))
    return (; model, synthetic, records, fixed_paths, problem, questions, last_visit, known_time)
end

function analyse(; full=false, chains=full ? 4 : 2, sweeps=full ? 10_000 : 100,
                 warmup=sweeps ÷ 4, pilot=StudyTools.pilot_budget(full))
    outbreak = study()
    plan = recommend(MersenneTwister(52), outbreak.problem, outbreak.questions...; chains, pilot)
    StudyTools.explain(plan)
    production = MersenneTwister(53)
    StudyTools.save_decision(plan, production; warmup, sweeps)
    fit = infer(production, outbreak.problem, plan; warmup, sweeps)
    result = posterior(fit, InfectedBy(1, 2))
    examples = realizations(MersenneTwister(54), fit, result; n=6)
    return (; outbreak, plan, fit, result, examples)
end

if abspath(PROGRAM_FILE) == @__FILE__
    analysis = analyse()
    display(posterior_estimates(analysis.fit))
    display(summary(analysis.result))
end

end
