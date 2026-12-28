# Build the plans with the public API. The reader can inspect the actual
# choices even with no Julia installation or internet connection.
module Plans

using Pathogen
using DataFrames, Distributions, PhyloModels
import Pathogen: DiseaseGraph

function fit(family, evidence)
    people = Population(DataFrame(id=1:4))
    outside = RateFormula(:outside)
    acquire = if family === :total
        (p,pop,i,s,k) -> p.outside + p.contact * count(==(:I),s)
    else
        SourceRates(outside, RateFormula(:contact) * ones(4,4))
    end
    genetics = if family === :phylo
        samples = [
            SequenceSample(1,1,1.75,DNASeq("AACC")),
            SequenceSample(2,2,5.00,DNASeq("ATCC")),
            SequenceSample(3,3,7.00,DNASeq("ATGC")),
            SequenceSample(4,1,8.00,DNASeq("ATCG")),
        ]
        GeneticData(JC69(0.08), samples; root=0.0)
    end
    kind = family === :phylo ? PhyloILM : family === :network ? TNILM : ILM
    model = EpidemicModel(kind, DiseaseGraph(:SIS), people, fill(:S,4), (0,12),
                         (acquire=acquire, recover=0.24); genetics)
    prior = (outside=Gamma(2,0.03), contact=Gamma(2,0.06))
    options = (priors=prior, parameters=(outside=0.06, contact=0.12))
    evidence === :complete && return MCMC(model; hidden=Int[], options...)
    evidence === :none && return MCMC(model; options...)
    schedule = VisitSchedule([(1,5.5),(4,2.0),(4,11.0)]; sensitivity=0.9, specificity=0.95)
    inputs = evidence === :pin ? [EventWindow(2,:acquire,2.0,2.0)] : EventWindow[]
    MCMC(model, schedule, fill(false,3); constraints=inputs, options...)
end

# One fully recorded outbreak. A has two episodes, each containing
# one of the sequence samples in the phylodynamic version.
function recorded()
    History(DiseaseGraph(:SIS), fill(:S,4), (0,12), [
        Event(1,1,:acquire,1.0),   Event(2,2,:acquire,2.0),
        Event(3,3,:acquire,3.25),  Event(4,1,:recover,4.0),
        Event(5,1,:acquire,6.25),  Event(6,3,:recover,8.5),
        Event(7,2,:recover,10.25),
    ])
end

function choices()
    entries = Dict{String,Any}()
    questions = (ever=EverInfected(4),
                 outside=ParameterValue(:outside),
                 order=Before(2,3),
                 source=InfectedBy(3,2))
    for family in (:total,:marginal,:network,:phylo), evidence in (:visits,:none,:pin,:complete)
        problem = fit(family,evidence)
        for (key,q) in pairs(questions)
            id = "$family-$evidence-$key"
            if family === :total && key === :source
                # The model supplies no source rates from which to draw links.
                try
                    recommend(problem,q)
                    error("A source plan requires a decomposition")
                catch err
                    err isa ArgumentError || rethrow()
                end
                continue
            end
            p = recommend(problem,q)
            entries[id] = (
                strategy=string(p.strategy), estimator=string(only(p.estimators)),
                steps=string.(nameof.(typeof.(p.schedule.moves))), printed=sprint(show,p),
            )
        end
    end
    @assert length(entries) == 60
    @assert entries["total-visits-order"].strategy == "paired"
    @assert "RateGibbs" in entries["marginal-visits-outside"].steps
    @assert "UpdateParameters" in entries["total-visits-outside"].steps
    @assert entries["marginal-visits-order"].strategy == "linked"
    @assert entries["network-visits-ever"].strategy == "conditional"
    @assert entries["phylo-complete-outside"].strategy == "fixed"
    entries
end

end
