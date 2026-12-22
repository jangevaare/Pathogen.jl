# Run from the repository root with the documentation project.
using Pathogen, StableRNGs, Test
include("question_diagnostics.jl")
import .QuestionDiagnostics as QD

@testset "Keep conditional answers at their original chain sweeps" begin
    rng = StableRNG(940)
    rows = DataFrame(index=Int[], question=String[], estimator=Symbol[], chain=Int[],
                     sweep=Int[], value=Union{Missing,Float64}[])
    for chain in 1:2, sweep in 1:80
        date = sweep % 3 == 0 ? missing : 10 + rand(rng)
        rare = chain == 1 && sweep in (1,25) ? Float64(sweep == 1) : missing
        push!(rows,(1,"Date",:draw,chain,sweep,date))
        push!(rows,(2,"Rare route",:draw,chain,sweep,rare))
        push!(rows,(3,"Absent episode",:draw,chain,sweep,missing))
        push!(rows,(4,"Stuck chains",:draw,chain,sweep,Float64(chain-1)))
    end
    report = QD.chain_precision(rows;seconds=2.)
    @test report.summary.used == [108,2,0,160]
    @test report.summary.occurrence ≈ [108/160,2/160,0.,1.]
    @test report.summary.estimate_status == [:estimated,:sparse,:absent,:sparse]
    @test report.summary.rhat[4] == Inf
    @test report.summary.mcse[1] > 0
    @test ismissing(report.summary.mcse[2])
    @test ismissing(report.summary.estimate[3])
    @test report.summary.bulk_ess_per_second[1] == report.summary.bulk_ess[1]/2
    @test sum(report.by_chain.presence_changes[report.by_chain.index .== 1]) > 0
    @test all(iszero,report.by_chain.value_changes[report.by_chain.index .== 4])
    @test_throws ArgumentError QD.chain_precision(rows[2:end,:])
    @test length(QD.question_trace(rows,1).subplots) == 2
end

@testset "Compare independent particle estimates and keep undefined fits" begin
    graph = DiseaseGraph(:SIS)
    model = EpidemicModel(ILM,graph,Population(DataFrame(id=[1])),[:S],(0.,3.),
                          (acquire=0.5,recover=0.5))
    fit = MCMC(model)
    date = InfectionDate(1)
    plan = sampling_plan(fit,date)
    draw(events) = HistoryDraw(History(graph,[:S],(0.,3.),events),NamedTuple(),nothing,
                               HistoryScore(0.,0.,0.,0.,0.))
    absent = draw(Event[])
    function independent_fit(time,occurrence;log_occurrence=log(occurrence))
        states = [absent,draw([Event(1,1,:acquire,time)])]
        weights = [1-occurrence,occurrence]
        return ParticleFit(fit,plan,2,states,weights,[log1p(-occurrence),log_occurrence],[1,2],DataFrame(),0.)
    end
    runs = [independent_fit(1.,0.25),independent_fit(2.,0.75)]
    report = QD.particle_precision(runs,date;seconds=[2.,3.])
    @test report.by_fit.occurrence ≈ [0.25,0.75]
    @test report.by_fit.effective_lineages ≈ [1.,1.]
    @test report.by_fit.elapsed_seconds ≈ [2.,3.] + report.by_fit.extraction_seconds
    @test report.summary.pooled_estimate ≈ [1.75]
    @test report.summary.pooled_mcse ≈ [0.375]
    @test report.summary.relative_occurrence_mcse ≈ [0.5]
    push!(runs,independent_fit(1.,0.))
    partial = QD.particle_precision(runs,date).summary
    @test partial.defined_fits == [2]
    @test partial.pooled_estimate ≈ [1.75]
    @test partial.mean_occurrence ≈ [1/3]

    rare_runs = [independent_fit(1.,0.;log_occurrence=-800.),
                independent_fit(2.,0.;log_occurrence=-801.)]
    rare = QD.particle_precision(rare_runs,date).summary
    @test rare.defined_fits == [2]
    @test rare.mean_occurrence == [0.]
    @test rare.log_mean_occurrence ≈ [-800. + log((1+exp(-1))/2)]
    @test rare.pooled_estimate ≈ [(1+2exp(-1))/(1+exp(-1))]
    @test only(rare.pooled_mcse) > 0
end
