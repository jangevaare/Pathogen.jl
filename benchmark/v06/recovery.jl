# Run separately from the short deterministic regression suite. Repeat each
# calculation independently and use the MCSE for the quantity being checked.
using Pathogen, Random, Test, Statistics, LinearAlgebra
include("../../docs/examples/sis/first_study.jl")
include("../../test/interaction_oracle.jl")

function check_recovery(seed; sweeps=10_000)
    study = TwoPersonStudy.study()
    reference = interaction_oracle(study.known_time, 0.8)
    plan = recommend(MersenneTwister(seed - 1), study.problem, study.questions...;
                     chains=4, pilot=(refine=4, warmup=64, sweeps=128, batches=8))
    display(plan)
    fit = infer(MersenneTwister(seed), study.problem, plan; warmup=250, sweeps)
    for (question, expected) in ((InfectedBy(2, 1), reference.to_other),
                                 (InfectedBy(1, 2), reference.from_other),
                                 (EverInfected(1; estimator=:draw), reference.acquired))
        answer = summary(posterior(fit, question))
        @test answer.effective_samples > 400
        @test answer.rhat < 1.05
        @test abs(answer.estimate - expected) <= 5 * answer.mcse
        println((; seed, answer.question, expected, answer.estimate, answer.mcse,
                 answer.effective_samples, answer.rhat))
    end
end

@testset "Recovery across independent runs" begin
    for seed in (53, 153, 253)
        check_recovery(seed)
    end
end
