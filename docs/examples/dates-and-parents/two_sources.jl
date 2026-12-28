module TwoSources

using Pathogen
using DataFrames, PhyloModels
import Pathogen: DiseaseGraph, replay

# Two possible transmission histories on the same roster. Only A and B
# were sampled. G was already infectious when follow-up began.
function compare(; day=8.0, share=0.5, differences=0, clock=1e-4, sites=10_000)
  6.5 < day <= 9.5 || throw(ArgumentError("Choose a day after A's infection through day 9.5"))
  0 < share < 1 || throw(ArgumentError("Give both sources positive weight"))
  0 <= differences <= sites || throw(ArgumentError("Check the number of differences"))

  graph = DiseaseGraph(SI)
  pop = Population(DataFrame(name=["G","A","B"]))
  history = History(graph, [:I,:S,:S], (5.0,10.0),
                    [Event(1,2,:infection,6.5), Event(2,3,:infection,day)])
  rates = SourceRates(0.0, [0.0 1.0 (1-share); 0.0 0.0 share; 0.0 0.0 0.0])
  # Under this symmetric model only the counts of matches and
  # differences matter. These two strings are arbitrary illustrations.
  samples = [SequenceSample(1,2,9,DNASeq(repeat("A",sites))),
             SequenceSample(2,3,10,DNASeq(repeat("C",differences)*repeat("A",sites-differences)))]
  m = EpidemicModel(PhyloILM, graph, pop, history.initial, history.window,
                    (infection=rates,); genetics=GeneticData(JC69(clock),samples))
  g, a, b = EpisodeID(1,0), EpisodeID(2,1), EpisodeID(3,2)
  score(p) = replay(m, history, NamedTuple();
                    sources=[Transmission(a,g), Transmission(b,p)])
  direct, shared = score(a), score(g)
  @assert isfinite(sum(direct)) && isfinite(sum(shared))
  posterior = 1 / (1 + exp(sum(shared) - sum(direct)))

  # Independent check. Trace the branches back from the two sample
  # times. If A was sampled before B acquired, their last common
  # ancestor on the direct tree is at A's sample time.
  function log_evidence(split)
    distance = (9-split) + (10-split)
    different = -expm1(-clock*distance)/4
    return differences*log(different) + (sites-differences)*log1p(-3different)
  end
  change = log_evidence(min(day,9)) - log_evidence(6.5)
  @assert isapprox(direct.genetic - shared.genetic, change; atol=1e-7)
  @assert isapprox(posterior, share/(share + (1-share)*exp(-change)); atol=1e-8)
  return (; day, differences, share, posterior)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
  for d in (7.0,8.0,9.0,9.5), k in (0,2,6)
    println(TwoSources.compare(; day=d,differences=k))
  end
end
