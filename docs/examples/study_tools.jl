module StudyTools

using Pathogen, Random, Serialization

# A short run exercises exactly the same decision as a longer study.
# Only the amount of work changes. A smoke test cannot establish precision.
pilot_budget(full=false) = full ?
    (refine=4, warmup=64, sweeps=128, batches=8) :
    (refine=1, warmup=4, sweeps=8, batches=2)

function explain(plan)
    assessment = plan.assessment
    display(plan)
    println("Completed ", assessment.rounds, " comparison rounds in ",
            round(assessment.elapsed; digits=3), " seconds of planning.")
    comparison = assessment.sampler
    if comparison !== nothing
        display(comparison.timing)
        isempty(comparison.skipped) || display(comparison.skipped)
        # Several questions may share one calculation. The elapsed time
        # in each row covers the whole set of answers for that schedule.
        display(comparison.comparisons)
    end
    return plan
end

# The full study workflow archives the exact decision before sampling.
# Keep ordinary notebooks free of side effects unless a directory is requested.
function save_decision(plan, production; warmup, sweeps, save_every=1)
    directory = get(ENV, "PATHOGEN_DECISIONS", "")
    isempty(directory) && return
    mkpath(directory)
    path = joinpath(directory, string(plan.problem.analysis_id, ".jls"))
    serialize(path, (; plan, production, warmup, sweeps, save_every, julia_version=VERSION))
    println("Saved the plan and production random stream in ", path)
end

# Keep the public calls visible in the introductory study. Other lessons
# share this small wrapper to keep their focus on the scientific question.
function analyse(problem, questions; planning, production, full=false,
                 chains=full ? 4 : 2, sweeps=full ? 10_000 : 100,
                 warmup=sweeps ÷ 4, save_every=1, pilot=pilot_budget(full))
    plan = recommend(planning, problem, questions...; chains, pilot)
    explain(plan)
    save_decision(plan, production; warmup, sweeps, save_every)
    return infer(production, problem, plan; warmup, sweeps, save_every)
end

end
