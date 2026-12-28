module StudyTools

using Pathogen, Random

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
        # Several questions may share one calculation. Inspect the full table
        # to see which question was charged for its elapsed time.
        display(comparison.comparisons)
    end
    return plan
end

# Keep the public calls visible in the introductory study. Other lessons
# share this small wrapper to keep their focus on the scientific question.
function analyse(problem, questions; planning, production, full=false,
                 chains=full ? 4 : 2, sweeps=full ? 10_000 : 100,
                 warmup=sweeps ÷ 4, save_every=1, pilot=pilot_budget(full))
    plan = recommend(planning, problem, questions...; chains, pilot)
    explain(plan)
    return infer(production, problem, plan; warmup, sweeps, save_every)
end

end
