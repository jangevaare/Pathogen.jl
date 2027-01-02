module KnownHistory

using Pathogen, LinearAlgebra
using DataFrames

function compare()
  pop = Population(DataFrame(id=1:4))
  W = ones(4,4) - I
  pressure = SourceRates(RateFormula(:epsilon), RateFormula(:beta) * W)
  disease = SIR(pressure, RateFormula(:gamma))
  model = ILM(pop, disease; initial=[:I, :S, :S, :S], window=(0, 6))
  events = [Event(1,2,:S => :I,1), Event(2,3,:S => :I,2),
            Event(3,1,:I => :R,3), Event(4,2,:I => :R,4), Event(5,3,:I => :R,6)]
  h = History(model, events)
  rows = DataFrame(beta=Float64[], gamma=Float64[], epsilon=Float64[], loglik=Float64[])
  for beta in (0.2,0.8), gamma in (0.5,0.1), epsilon in (0.0,0.1)
    p = (; beta, gamma, epsilon)
    problem = InferenceProblem(model; parameters=p)
    score = loglikelihood(problem, EpidemicState(h))
    hand = log(beta+epsilon) + log(2beta+epsilon) - 14beta - 9epsilon +
           3log(gamma) - 10gamma
    @assert isapprox(score, hand; atol=1e-10)
    push!(rows, (beta, gamma, epsilon, score))
  end
  return rows
end

end

if abspath(PROGRAM_FILE) == @__FILE__
  display(KnownHistory.compare())
end
