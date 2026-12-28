# julia --project=docs "docs/examples/progression/custom_course.jl"
using Pathogen, Random
using DataFrames
import Pathogen: simulate!

function custom_course(rng=MersenneTwister(921))
    states = [:at_risk, :latent, :mild, :severe, :recovering,
              :in_care, :isolated, :protected, :discharged]
    process = DiseaseProcess(states...; infectious=[:mild, :severe])
    people = Population(DataFrame(household=repeat(1:10, inner=4)))
    same_home = [a == b ? 0.4 : 0.0 for a in people.risks.household, b in people.risks.household]
    process[:at_risk, :latent, :household] = Acquisition(SourceRates(0.0, same_home))
    process[:at_risk, :latent, :community] = Acquisition(0.08)
    process[:latent, :mild] = 0.6
    process[:latent, :severe] = 0.2
    process[:mild, :isolated] = 0.1
    process[:severe, :in_care] = 0.6
    process[:mild, :recovering] = 0.2
    process[:in_care, :discharged] = 0.15
    process[:isolated, :protected] = 0.4
    process[:recovering, :protected] = 0.5
    process[:protected, :at_risk] = 0.25
    model = ILM(people, process; initial=fill(:at_risk, 40), window=(0, 30))
    history = simulate!(rng, Simulation(model)).history
    @assert isfinite(logtarget(InferenceProblem(model), EpidemicState(history)))
    return history
end
