# julia --project=docs "examples/Disease Progression and Reporting/custom_course.jl"
using Pathogen, Plots, Random

function custom_course(rng=MersenneTwister(921))
    states = [:at_risk, :latent, :mild, :severe, :recovering,
              :in_care, :isolated, :protected, :discharged]
    transitions = [
        Transition(:household, :at_risk, :latent; acquisition=true),
        Transition(:community, :at_risk, :latent; acquisition=true),
        Transition(:mild_onset, :latent, :mild),
        Transition(:severe_onset, :latent, :severe),
        Transition(:isolate, :mild, :isolated),
        Transition(:admit, :severe, :in_care),
        Transition(:improve, :mild, :recovering),
        Transition(:return_home, :in_care, :discharged),
        Transition(:clear, :isolated, :protected),
        Transition(:recover, :recovering, :protected),
        Transition(:wane, :protected, :at_risk)]
    graph = DiseaseGraph(states, transitions; infectious=[:mild, :severe],
                         labels=Dict(:at_risk => "At risk", :in_care => "In care"),
                         colors=Dict(:severe => :firebrick, :at_risk => :slateblue))
    pop = Population(DataFrame(household=repeat(1:10, inner=4)))
    same_home = [a == b ? 0.4 : 0.0 for a in pop.risks.household, b in pop.risks.household]
    rates = (household=SourceRates(0.0, same_home), community=0.08, mild_onset=0.6,
             severe_onset=0.2, isolate=0.1, admit=0.6, improve=0.2, return_home=0.15,
             clear=0.4, recover=0.5, wane=0.25)
    model = EpidemicModel(ContinuousTimeILM, graph, pop, fill(:at_risk, 40), (0, 30), rates)
    simulation = simulate!(rng, Simulation(model))
    h = simulation.history
    @assert isfinite(sum(replay(model, h)))
    display(summary(h))
    return plot(h; legend=:outerright, size=(940, 480), linewidth=1.7)
end

if abspath(PROGRAM_FILE) == @__FILE__
    display(custom_course())
end
