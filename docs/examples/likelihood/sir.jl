module KnownHistory

using Pathogen, LinearAlgebra
using DataFrames
import Pathogen: DiseaseGraph, replay

function compare()
  g = DiseaseGraph(SIR)
  pop = Population(DataFrame(id=1:4))
  W = ones(4,4) - I
  pressure = SourceRates(RateFormula(:epsilon), RateFormula(:beta) * W)
  rates = (infection=pressure, removal=RateFormula(:gamma))
  model = EpidemicModel(ILM, g, pop, [:I,:S,:S,:S], (0,6), rates)
  events = [Event(1,2,:infection,1), Event(2,3,:infection,2),
            Event(3,1,:removal,3), Event(4,2,:removal,4), Event(5,3,:removal,6)]
  h = History(g, model.initial, model.window, events)
  rows = DataFrame(beta=Float64[], gamma=Float64[], epsilon=Float64[], loglik=Float64[])
  for beta in (0.2,0.8), gamma in (0.5,0.1), epsilon in (0.0,0.1)
    p = (; beta, gamma, epsilon)
    score = replay(model, h, p)
    hand = log(beta+epsilon) + log(2beta+epsilon) - 14beta - 9epsilon +
           3log(gamma) - 10gamma
    @assert isapprox(score.epidemic, hand; atol=1e-10)
    push!(rows, (beta, gamma, epsilon, score.epidemic))
  end
  return rows
end

end

if abspath(PROGRAM_FILE) == @__FILE__
  display(KnownHistory.compare())
end
