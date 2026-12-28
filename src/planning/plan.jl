# Plans bind a reusable sweep and estimators to a particular analysis.
# Neither the schedule nor the plan owns any adaptation state or draws.
"""
    SamplingPlan

A checked update schedule and estimators for one analysis. After a pilot,
`starts` contains one complete state per chain. Sampling always copies
these states and starts fresh random streams and adaptation counters.
Inspect `assessment` for the evidence behind a recommendation.
"""
struct SamplingPlan{P,S,A,B}
  problem::P
  strategy::Symbol
  schedule::S
  questions::Vector{InferenceQuestion}
  estimators::Vector{Symbol}
  notes::Vector{String}
  assessment::A
  starts::B
  chains::Union{Int,Nothing}
end

SamplingPlan(problem, strategy, schedule, questions, estimators, notes, assessment) =
  SamplingPlan(problem, strategy, schedule, questions, estimators, notes, assessment, nothing, nothing)
